"""S3 - Divert envelope (reachability) in the 3 x 3 m net.

Question: when the target pad is switched mid-descent, which switches are physically
possible at each time-to-go? Point-mass model, convex trajectory optimisation with
lossless convexification of the thrust bounds (Acikmese & Blackmore; Malyuta et al.
tutorial, arXiv 2106.09125).

Run:  python -m sims.s3_envelope
See sims/README_s3.md for the derivation.
"""
import json
import time
import warnings

import cvxpy as cp
import numpy as np

from sims.common import plotting as pl
from sims.common.atmosphere import density, gravity
from sims.common.battery import Battery
from sims.common.params import P, sweep
from sims.common.thrust import ThrustMap

# "optimal_inaccurate" answers are kept, but only count as reachable if check_path() passes
warnings.filterwarnings("ignore", message="Solution may be inaccurate")

REACHABLE, INFEASIBLE, CHECK_FAILED, SOLVER_ERROR = "reachable", "infeasible", "check_failed", "solver_error"


# ============================================================================ vehicle limits
def accel_limits(mass):
    """Thrust acceleration range [m/s^2] at END of pack (S1 model, 20 C), minus the control reserve."""
    bat = Battery()
    T_max, _, _ = bat.full_throttle(bat.v_end, ThrustMap(), density(20))
    T_hi = (1 - P("propulsion.control_reserve_fraction")) * T_max
    T_lo = P("propulsion.thrust_min_fraction") * T_max
    return T_lo / mass, T_hi / mass


# ============================================================================ nominal descent (start states)
def nominal_state(t_go, dim=2):
    """State on the nominal vertical min-jerk descent onto pad A with t_go seconds left."""
    H, Tn = P("s3.start_height"), P("s3.nominal_time")
    s = np.clip(1.0 - t_go / Tn, 0.0, 1.0)
    z = H * (1 - (10 * s**3 - 15 * s**4 + 6 * s**5))
    vz = -H * (30 * s**2 - 60 * s**3 + 30 * s**4) / Tn
    r = np.zeros(dim)
    v = np.zeros(dim)
    r[0], r[-1], v[-1] = P("s3.pad_a_x"), z, vz
    return r, v


# ============================================================================ convex problem
class DivertProblem:
    """Fixed-time-of-flight divert, built once with cvxpy Parameters and re-solved many times.

    Variables (N steps of length dt, zero-order-hold thrust acceleration):
        r[k], v[k]   position, velocity at node k = 0..N
        u[k]         thrust acceleration (thrust / mass) on step k
        sigma[k]     slack: upper bound on |u[k]| (lossless convexification)
    """

    def __init__(self, dim=2, N=None, keepout=False, level=False):
        self.dim, self.N = dim, (P("s3.n_nodes") if N is None else N)
        N, d = self.N, dim
        self.g = gravity()
        self.p = dict(
            r0=cp.Parameter(d), v0=cp.Parameter(d), rf=cp.Parameter(d),
            dt=cp.Parameter(nonneg=True), hdt2=cp.Parameter(nonneg=True),
            u_lo=cp.Parameter(nonneg=True), u_hi=cp.Parameter(nonneg=True),
            cos_tilt=cp.Parameter(nonneg=True), tan_gs=cp.Parameter(nonneg=True),
        )
        p = self.p
        r, v = cp.Variable((N + 1, d)), cp.Variable((N + 1, d))
        u, sig = cp.Variable((N, d)), cp.Variable(N)
        self.r, self.v, self.u, self.sig = r, v, u, sig
        G = np.zeros((N, d))
        G[:, -1] = self.g
        half = P("s3.net_half_width") - P("airframe.vehicle_radius")
        cons = [
            r[0] == p["r0"], v[0] == p["v0"], r[N] == p["rf"], v[N] == 0,
            # exact discretisation of r'' = u - g with u held constant over each step
            r[1:] == r[:-1] + p["dt"] * v[:-1] + p["hdt2"] * u - p["hdt2"] * G,
            v[1:] == v[:-1] + p["dt"] * u - p["dt"] * G,
            # lossless convexification of  u_lo <= |u| <= u_hi  and the tilt cone
            cp.norm(u, 2, axis=1) <= sig, sig >= p["u_lo"], sig <= p["u_hi"],
            u[:, -1] >= p["cos_tilt"] * sig,
            # room: floor, ceiling, net walls
            r[:, -1] >= 0, r[:, -1] <= P("s3.net_height") - P("airframe.vehicle_radius"),
            r[:, :-1] <= half, r[:, :-1] >= -half,
        ]
        if level:            # analytic check: stay at constant height (z = z0 everywhere)
            cons.append(r[:, -1] == p["r0"][-1])
        else:                # approach cone above the pad (tan_gs = 0 -> floor only)
            w = cp.Variable((N + 1, d - 1))          # horizontal offset from the pad (keeps it DPP)
            cons += [w == r[:, :-1] - np.ones((N + 1, 1)) @ cp.reshape(p["rf"][:-1], (1, d - 1), order="C"),
                     p["tan_gs"] * cp.norm(w, 2, axis=1) <= r[:, -1]]
        if keepout:
            # one linear side constraint per node: n_k . p_xy_k >= b_k  (n_k, b_k chosen outside)
            self.p["n"] = cp.Parameter((N + 1, d - 1))
            self.p["b"] = cp.Parameter(N + 1)
            cons.append(cp.sum(cp.multiply(self.p["n"], r[:, :-1]), axis=1) >= self.p["b"])
        # cost = battery energy: electrical power ~ T^1.5 (momentum theory, S1), so minimise sum sigma^1.5
        self.prob = cp.Problem(cp.Minimize(cp.sum(cp.power(sig, 1.5))), cons)
        assert self.prob.is_dcp(dpp=True)

    def solve(self, r0, v0, rf, tf, mass=None, tilt_deg=None, glideslope_deg=None, u_bounds=None, n=None, b=None):
        mass = P("mass.cap") if mass is None else mass
        tilt = P("s3.tilt_cone") if tilt_deg is None else tilt_deg
        gs = P("s3.glideslope") if glideslope_deg is None else glideslope_deg
        u_lo, u_hi = accel_limits(mass) if u_bounds is None else u_bounds
        dt = tf / self.N
        vals = dict(r0=r0, v0=v0, rf=rf, dt=dt, hdt2=0.5 * dt**2, u_lo=u_lo, u_hi=u_hi,
                    cos_tilt=np.cos(np.deg2rad(tilt)), tan_gs=np.tan(np.deg2rad(gs)))
        if n is not None:
            vals["n"], vals["b"] = n, b
        for k, val in vals.items():
            self.p[k].value = val
        t0 = time.perf_counter()
        try:
            self.prob.solve(solver=cp.CLARABEL)
            status = self.prob.status
        except cp.error.SolverError:
            status = "solver_error"
        t_solve = time.perf_counter() - t0
        res = dict(status=status, solve_time=t_solve, tf=tf, dt=dt, mass=mass, tilt=tilt, gs=gs,
                   u_lo=u_lo, u_hi=u_hi, r0=np.array(r0), v0=np.array(v0), rf=np.array(rf))
        if status in ("optimal", "optimal_inaccurate"):
            res.update(r=self.r.value.copy(), v=self.v.value.copy(), u=self.u.value.copy(), sig=self.sig.value.copy())
        return res


# ============================================================================ post-solve checks
def path_at(res, t):
    """Continuous-time position/velocity/accel of a solved path (constant accel within each step)."""
    k = np.clip((t / res["dt"]).astype(int), 0, len(res["u"]) - 1)
    tau = t - k * res["dt"]
    a = res["u"][k].copy()
    a[:, -1] -= gravity()
    pos = res["r"][k] + res["v"][k] * tau[:, None] + 0.5 * a * tau[:, None] ** 2
    vel = res["v"][k] + a * tau[:, None]
    return pos, vel, a


def check_path(res, keepout=None, tol=None):
    """Independent check of a solved path: thrust range, cone, floor (between nodes too), glideslope,
    walls, boundary conditions, dynamics re-integration, keep-out. Returns dict of booleans + 'ok'."""
    tol = P("s3.check_tol") if tol is None else tol
    u, r, v = res["u"], res["r"], res["v"]
    g = gravity()
    un = np.linalg.norm(u, axis=1)
    c = {}
    c["thrust_max"] = bool(np.all(un <= res["u_hi"] * (1 + tol)))
    c["thrust_min"] = bool(np.all(un >= res["u_lo"] * (1 - tol)))          # catches a loose relaxation
    c["lossless"] = bool(np.all(np.abs(un - res["sig"]) <= tol * res["u_hi"]))
    tilt = np.degrees(np.arccos(np.clip(u[:, -1] / np.maximum(un, 1e-9), -1, 1)))
    c["cone"] = bool(np.all(tilt <= res["tilt"] + np.degrees(tol)))
    t_fine = np.linspace(0, res["tf"], 20 * len(u) + 1)
    pf, _, _ = path_at(res, t_fine)
    c["floor"] = bool(np.all(pf[:, -1] >= -tol))
    half = P("s3.net_half_width") - P("airframe.vehicle_radius")
    c["walls"] = bool(np.all(np.abs(pf[:, :-1]) <= half + tol))
    dxy = np.linalg.norm(r[:, :-1] - res["rf"][:-1], axis=1)
    c["glideslope"] = bool(np.all(dxy * np.tan(np.radians(res["gs"])) <= r[:, -1] + tol))
    c["start"] = bool(np.allclose(r[0], res["r0"], atol=tol) and np.allclose(v[0], res["v0"], atol=tol))
    c["land_pos"] = bool(np.linalg.norm(r[-1] - res["rf"]) <= tol)
    c["land_vel"] = bool(np.linalg.norm(v[-1]) <= tol)
    # re-integrate the dynamics from the start with the solved thrust (independent of the solver)
    rr, vv = res["r0"].astype(float).copy(), res["v0"].astype(float).copy()
    for k in range(len(u)):
        a = u[k].copy()
        a[-1] -= g
        rr = rr + vv * res["dt"] + 0.5 * a * res["dt"] ** 2
        vv = vv + a * res["dt"]
    c["dynamics"] = bool(np.linalg.norm(rr - res["rf"]) <= tol and np.linalg.norm(vv) <= tol)
    if keepout is not None:
        centre, radius = keepout
        dist = np.linalg.norm(pf[:, :-1] - centre, axis=1)
        c["keepout"] = bool(np.all(dist >= radius - tol))
    c["ok"] = all(c.values())
    return c


def classify(res, keepout=None):
    if res["status"] in ("infeasible", "infeasible_inaccurate"):
        return INFEASIBLE, None
    if res["status"] not in ("optimal", "optimal_inaccurate"):
        return SOLVER_ERROR, None
    chk = check_path(res, keepout)
    return (REACHABLE if chk["ok"] else CHECK_FAILED), chk


# ============================================================================ reachability map
def grid_axes():
    d0, d1, nd = P("s3.divert_grid")
    t0, t1, nt = P("s3.tgo_grid")
    return np.linspace(d0, d1, int(nd)), np.linspace(t0, t1, int(nt))


def reach_map(mass=None, tilt_deg=None, d_ax=None, t_ax=None, prob=None):
    """Feasibility of every (divert distance, time-to-go). Nothing is dropped: every cell gets a status."""
    prob = DivertProblem(2) if prob is None else prob
    if d_ax is None:
        d_ax, t_ax = grid_axes()
    status = np.empty((len(t_ax), len(d_ax)), dtype=object)
    times = np.zeros_like(status, dtype=float)
    fails = []
    for i, tg in enumerate(t_ax):
        r0, v0 = nominal_state(tg)
        for j, d in enumerate(d_ax):
            rf = np.array([P("s3.pad_a_x") + d, 0.0])
            res = prob.solve(r0, v0, rf, tg, mass=mass, tilt_deg=tilt_deg)
            st, chk = classify(res)
            status[i, j], times[i, j] = st, res["solve_time"]
            if st == CHECK_FAILED:
                fails.append((float(d), float(tg), {k: v for k, v in chk.items() if not v}))
    return dict(d=d_ax, t=t_ax, status=status, solve_time=times, check_failures=fails)


def min_time(d, mass=None, tilt_deg=None, prob=None, lo=0.2, hi=None, iters=14, start=None, **kw):
    """Bisection over the fixed time of flight: smallest t_go that is reachable for divert d."""
    prob = DivertProblem(2) if prob is None else prob
    hi = P("s3.nominal_time") if hi is None else hi

    def ok(tg):
        r0, v0 = nominal_state(tg) if start is None else start
        rf = np.array([r0[0] + d, 0.0]) if start is None else np.array([r0[0] + d, r0[-1]])
        return classify(prob.solve(r0, v0, rf, tg, mass=mass, tilt_deg=tilt_deg, **kw))[0] == REACHABLE
    if not ok(hi):
        return np.nan
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return hi


# ============================================================================ 3-D keep-out example
def keepout_geometry():
    """Pillar between pad A and pad B; radius includes the vehicle's own radius."""
    centre = np.array(P("s3.keepout_center"), dtype=float)
    return centre, P("s3.keepout_radius") + P("airframe.vehicle_radius")


def solve_with_keepout(prob, r0, v0, rf, tf, side, iters=3, **kw):
    """Keep-out by linear side constraints. Guess a path bending to `side` (+1 left / -1 right),
    put a tangent half-plane between each guessed node and the pillar, solve, re-linearise about
    the solution and solve again. Each half-plane lies outside the pillar, so the result is safe
    at every node (checked between nodes afterwards)."""
    c, rad = keepout_geometry()
    N = prob.N
    s = np.linspace(0, 1, N + 1)
    a, b = r0[:2], rf[:2]
    along = (b - a) / np.linalg.norm(b - a)
    perp = np.array([-along[1], along[0]])
    guess = a + np.outer(s, b - a) + side * np.outer(np.sin(np.pi * s), perp) * (rad + 0.3)
    res = None
    for _ in range(iters):
        nvec = guess - c
        nvec /= np.linalg.norm(nvec, axis=1, keepdims=True)
        bvec = nvec @ c + rad
        res = prob.solve(r0, v0, rf, tf, n=nvec, b=bvec, **kw)
        if res["status"] not in ("optimal", "optimal_inaccurate"):
            break
        guess = res["r"][:, :2]
    return res


# ============================================================================ S2 tracking of S3 paths
def energy_J(res):
    """Battery energy of a solved path: sum of P(T) dt with the S1 power model (20 C)."""
    T = res["mass"] * res["sig"]
    return float(np.sum(ThrustMap().power(T, Battery().v_full, density(20))) * res["dt"])


def make_ref_batch(paths):
    """Reference [x, z, vx, vz, ax, az] for many 2-D paths at once; after tf, sink at land speed."""
    vl = P("control.s1_land_speed")

    def f(t):
        out = np.zeros((len(paths), 6))
        for i, res in enumerate(paths):
            if t < res["tf"]:
                pos, vel, acc = path_at(res, np.array([t]))
                out[i] = [pos[0, 0], pos[0, 1], vel[0, 0], vel[0, 1], acc[0, 0], acc[0, 1]]
            else:
                out[i] = [res["rf"][0], -vl * (t - res["tf"]), 0.0, -vl, 0.0, 0.0]
        return out
    return f


def track_paths(paths, controller):
    from sims import s2_planar as s2
    n = len(paths)
    s0 = np.zeros((n, s2.NX))
    for i, res in enumerate(paths):
        s0[i, s2.X], s0[i, s2.Z] = res["r0"]
        s0[i, s2.VX], s0[i, s2.VZ] = res["v0"]
    t_end = max(r["tf"] for r in paths) + 2.0
    out = s2.simulate(controller, n, t_end, make_ref_batch(paths), s0=s0, stop_on_floor=True)
    err = np.abs(out["land_x"] - np.array([r["rf"][0] for r in paths]))
    return out, err


# ============================================================================ main: plots
def main():
    pl.setup()
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    rng = np.random.default_rng(P("s3.seed"))
    summary = {}
    g = gravity()
    prob2 = DivertProblem(2)
    d_ax, t_ax = grid_axes()
    cmap = ListedColormap(["#cce3fd", "#257de0"])     # unreachable (pale), reachable (blue)

    def draw_map(ax, mp, title, boundary=None):
        reach = (mp["status"] == REACHABLE).astype(float)
        ax.grid(False)
        ax.pcolormesh(mp["d"], mp["t"], reach, cmap=cmap, vmin=0, vmax=1, shading="nearest")
        bad = np.argwhere(mp["status"] == CHECK_FAILED)
        if len(bad):
            ax.plot(mp["d"][bad[:, 1]], mp["t"][bad[:, 0]], "x", color=pl.LIMIT, ms=6, label="solved but failed check")
        err = np.argwhere(mp["status"] == SOLVER_ERROR)
        if len(err):
            ax.plot(mp["d"][err[:, 1]], mp["t"][err[:, 0]], "s", mfc="none", color=pl.INK, ms=5, label="solver error")
        if boundary is not None:
            ax.plot(boundary[0], boundary[1], color=pl.C[1], lw=2, label="min time-to-go (bisection)")
        ax.set(xlabel="Divert distance [m]", ylabel="Time-to-go at switch [s]", title=title)

    # ---------------------------------------------------------------- baseline map
    base = reach_map(prob=prob2)
    d_fine = np.linspace(d_ax[1] / 2, d_ax[-1], 25)
    bound = np.array([min_time(d, prob=prob2) for d in d_fine])
    fig, ax = plt.subplots(figsize=(7.5, 5))
    draw_map(ax, base, "Reachable pad switches (750 g, 20 deg cone, end of pack)", (d_fine, bound))
    a_lvl = g * np.tan(np.deg2rad(P("s3.tilt_cone")))
    ax.plot(d_fine, 2 * np.sqrt(d_fine / a_lvl), color=pl.INK, ls="--", lw=1.2,
            label="2 sqrt(d / g tan 20 deg): level rest-to-rest")
    gs_alt = P("s3.glideslope_alt")
    bound_gs = np.array([min_time(d, prob=prob2, glideslope_deg=gs_alt) for d in d_fine])
    ax.plot(d_fine, bound_gs, color=pl.C[2], lw=2, ls="-.", label=f"min time-to-go with a {gs_alt:.0f} deg approach cone")
    ax.legend(loc="lower right", fontsize=8, frameon=True)
    ax.text(0.05, 3.85, "blue = reachable, pale = unreachable", fontsize=8, color=pl.INK)
    pl.save(fig, "s3", "reachable_map.png")
    n_total = base["status"].size
    summary["baseline"] = {s: int((base["status"] == s).sum()) for s in (REACHABLE, INFEASIBLE, CHECK_FAILED, SOLVER_ERROR)}
    summary["baseline"]["total_cells"] = int(n_total)
    summary["baseline"]["check_failures"] = base["check_failures"]
    summary["min_tgo_s"] = {f"{d:.2f}m": float(t) for d, t in zip(d_fine, bound)}
    summary["min_tgo_s_glideslope_alt"] = {f"{d:.2f}m": float(t) for d, t in zip(d_fine, bound_gs)}
    summary["accel_limits_750g"] = accel_limits(P("mass.cap"))

    # ---------------------------------------------------------------- mass and tilt small multiples
    fig, axs = plt.subplots(2, 3, figsize=(13, 8), sharex=True, sharey=True)
    maps = {}
    for j, m in enumerate((sweep("mass.cap")[0], P("mass.cap"), sweep("mass.cap")[1])):
        mp = base if m == P("mass.cap") else reach_map(mass=m, prob=prob2)
        maps[f"{m * 1e3:.0f}g"] = mp
        bd = np.array([min_time(d, mass=m, prob=prob2, iters=10) for d in d_fine])
        draw_map(axs[0, j], mp, f"{m * 1e3:.0f} g, 20 deg cone", (d_fine, bd))
        summary[f"min_tgo_2m_{m * 1e3:.0f}g"] = float(np.interp(2.0, d_fine, bd))
    for j, tl in enumerate((sweep("s3.tilt_cone")[0], P("s3.tilt_cone"), sweep("s3.tilt_cone")[1])):
        mp = base if tl == P("s3.tilt_cone") else reach_map(tilt_deg=tl, prob=prob2)
        maps[f"{tl:.0f}deg"] = mp
        bd = np.array([min_time(d, tilt_deg=tl, prob=prob2, iters=10) for d in d_fine])
        draw_map(axs[1, j], mp, f"750 g, {tl:.0f} deg cone", (d_fine, bd))
        summary[f"min_tgo_2m_{tl:.0f}deg"] = float(np.interp(2.0, d_fine, bd))
    for a in axs.flat:
        a.label_outer()
    axs[0, 0].legend(loc="lower right", fontsize=7, frameon=True)
    fig.suptitle("Reachability vs mass (top) and tilt cone (bottom); blue = reachable", fontweight="bold")
    pl.save(fig, "s3", "reachable_mass_tilt.png")
    summary["cells_reachable"] = {k: int((v["status"] == REACHABLE).sum()) for k, v in maps.items()}
    all_times = np.concatenate([v["solve_time"].ravel() for v in maps.values()])

    # ---------------------------------------------------------------- 3-D example with keep-out
    prob3 = DivertProblem(3, keepout=True)
    c, rad = keepout_geometry()
    tg = P("s3.keepout_example_tgo")
    r0, v0 = nominal_state(tg, dim=3)
    xa, xb = P("s3.keepout_example_x")
    r0[0], r0[1] = xa, 0.0
    rf = np.array([xb, 0.0, 0.0])
    sols = {}
    t3 = []
    for side, name in ((1, "left"), (-1, "right")):
        res = solve_with_keepout(prob3, r0, v0, rf, tg, side)
        t3.append(res["solve_time"])
        st, chk = classify(res, keepout=(c, rad))
        sols[name] = (res, st, chk)
    best = min((k for k in sols if sols[k][1] == REACHABLE), key=lambda k: energy_J(sols[k][0]), default=None)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
    th = np.linspace(0, 2 * np.pi, 100)
    axs[0].fill(c[0] + P("s3.keepout_radius") * np.cos(th), c[1] + P("s3.keepout_radius") * np.sin(th), color=pl.LIMIT, alpha=0.5)
    axs[0].plot(c[0] + rad * np.cos(th), c[1] + rad * np.sin(th), color=pl.LIMIT, lw=1, ls="--")
    axs[0].plot([r0[0], rf[0]], [r0[1], rf[1]], color=pl.INK2, lw=1.5, ls=":", label="straight line (ArduPilot-style reposition)")
    for ci, (name, (res, st, chk)) in enumerate(sols.items()):
        if res.get("r") is None:
            continue
        pf, _, _ = path_at(res, np.linspace(0, res["tf"], 400))
        lab = f"optimal, pass {name}: {st}, {energy_J(res):.0f} J" + (" (best)" if name == best else "")
        axs[0].plot(pf[:, 0], pf[:, 1], color=pl.C[ci], label=lab)
        axs[1].plot(pf[:, 0], pf[:, 2], color=pl.C[ci], label=f"pass {name}")
    s_line = np.linspace(0, 1, 50)
    axs[1].plot(r0[0] + (rf[0] - r0[0]) * s_line, r0[2] + (rf[2] - r0[2]) * s_line, color=pl.INK2, ls=":", lw=1.5,
                label="straight line")
    axs[1].axvspan(c[0] - P("s3.keepout_radius"), c[0] + P("s3.keepout_radius"), color=pl.LIMIT, alpha=0.25)
    axs[0].plot(*r0[:2], "o", color=pl.INK); axs[0].plot(*rf[:2], "s", color=pl.INK)
    axs[0].text(r0[0], r0[1] - 0.15, "switch point", fontsize=8, ha="center")
    axs[0].text(rf[0], rf[1] - 0.15, "new pad", fontsize=8, ha="center")
    half = P("s3.net_half_width")
    axs[0].set(xlim=(-half, half), ylim=(-half, half), aspect="equal", xlabel="x [m]", ylabel="y [m]",
               title=f"Top view: {xb - xa:.0f} m divert, {tg} s to go, pillar keep-out")
    axs[1].set(xlabel="x [m]", ylabel="Height z [m]", title="Side view (pillar shaded)")
    axs[0].legend(fontsize=7, loc="upper left", frameon=True)
    axs[1].legend(fontsize=8)
    pl.save(fig, "s3", "example_paths_keepout.png")
    summary["keepout_example"] = {k: {"status": v[1], "energy_J": energy_J(v[0]) if v[0].get("sig") is not None else None,
                                      "solve_time_s": float(v[0]["solve_time"])} for k, v in sols.items()}
    summary["keepout_best_side"] = best
    # 3-D vs 2-D consistency on the baseline grid (in-plane diverts)
    prob3n = DivertProblem(3)
    agree, tested = 0, 0
    for _ in range(25):
        i, j = rng.integers(len(t_ax)), rng.integers(len(d_ax))
        a, b = nominal_state(t_ax[i], 3)
        res = prob3n.solve(a, b, np.array([P("s3.pad_a_x") + d_ax[j], 0, 0]), t_ax[i])
        t3.append(res["solve_time"])
        agree += (classify(res)[0] == REACHABLE) == (base["status"][i, j] == REACHABLE)
        tested += 1
    summary["3d_vs_2d_agreement"] = f"{agree}/{tested}"

    # ---------------------------------------------------------------- 20 optimal paths tracked by the S2 vehicle
    reach_idx = np.argwhere(base["status"] == REACHABLE)
    reach_idx = reach_idx[base["d"][reach_idx[:, 1]] >= 0.3]
    pick = reach_idx[rng.choice(len(reach_idx), P("s3.n_tracked_paths"), replace=False)]
    paths = []
    for i, j in pick:
        r0p, v0p = nominal_state(t_ax[i])
        paths.append(prob2.solve(r0p, v0p, np.array([P("s3.pad_a_x") + d_ax[j], 0.0]), t_ax[i]))
    tol = P("s3.landing_tol")
    fig, axs = plt.subplots(1, 2, figsize=(13, 5))
    track = {}
    for ci, ctl in enumerate(("pid", "lqr")):
        out, err = track_paths(paths, ctl)
        track[ctl] = err
        if ci == 0:
            for k in range(4):
                pf, _, _ = path_at(paths[k], np.linspace(0, paths[k]["tf"], 200))
                axs[0].plot(pf[:, 0], pf[:, 1], color=pl.INK2, lw=1, ls="--", label="optimal path" if k == 0 else None)
        for k in range(4):
            axs[0].plot(out["x"][:, k], out["z"][:, k], color=pl.C[ci], lw=1.4,
                        label=("cascaded PID" if ctl == "pid" else "LQR") if k == 0 else None)
    axs[0].set(xlabel="x [m]", ylabel="Height z [m]", title="4 of the 20 optimal diverts flown by the S2 vehicle", ylim=(-0.05, None))
    axs[0].legend(fontsize=8)
    dd = np.array([p["rf"][0] - p["r0"][0] for p in paths])
    tt = np.array([p["tf"] for p in paths])
    margin = tt / np.interp(dd, d_fine, bound)          # time-to-go / minimum possible time-to-go
    for ci, ctl in enumerate(("pid", "lqr")):
        axs[1].plot(margin, np.minimum(track[ctl], 0.5) * 100, "o", color=pl.C[ci], ms=7,
                    label=f"{'cascaded PID' if ctl == 'pid' else 'LQR'}: {np.sum(track[ctl] <= tol)}/{len(paths)} within 10 cm")
    axs[1].axhline(tol * 100, color=pl.LIMIT, lw=1.5)
    axs[1].set_xscale("log")
    axs[1].set_xticks([1, 1.5, 2, 3, 4, 6], ["1", "1.5", "2", "3", "4", "6"])
    axs[1].set(ylabel="Landing error |x - pad| [cm] (capped at 50)",
               xlabel="Time margin = time-to-go / minimum time-to-go for that distance [-]",
               title="Landing error of 20 tracked optimal paths (line = 10 cm)")
    axs[1].legend(fontsize=8)
    pl.save(fig, "s3", "tracked_paths.png")
    summary["tracking"] = {c: {"within_10cm": int(np.sum(e <= tol)), "median_cm": float(np.nanmedian(e) * 100),
                               "max_cm": float(np.nanmax(e) * 100)} for c, e in track.items()}
    summary["tracking_paths"] = [{"d": float(d), "tgo": float(t), "margin": float(mg), "pid_cm": float(a * 100),
                                  "lqr_cm": float(b * 100)} for d, t, mg, a, b in zip(dd, tt, margin, track["pid"], track["lqr"])]
    for c, e in track.items():
        bad = margin[e > tol]
        summary["tracking"][c]["all_within_10cm_above_margin"] = float(bad.max()) if len(bad) else 1.0

    # ---------------------------------------------------------------- solve times
    fig, ax = plt.subplots(figsize=(7, 4))
    bins = np.logspace(np.log10(max(min(all_times.min(), min(t3)), 1e-4)), np.log10(max(all_times.max(), max(t3))), 40)
    ax.hist(all_times * 1e3, bins=bins * 1e3, color=pl.C[0], label=f"2-D map solves (n = {len(all_times)})")
    ax.hist(np.array(t3) * 1e3, bins=bins * 1e3, color=pl.C[1], label=f"3-D solves (n = {len(t3)})")
    ax.set_xscale("log")
    ax.set(xlabel="Solve time per problem [ms] (Clarabel, warm parameters, this PC)", ylabel="Number of problems",
           title="Solve time per fixed-time problem")
    ax.legend(fontsize=8)
    pl.save(fig, "s3", "solve_times.png")
    summary["solve_time_ms"] = {"2d_median": float(np.median(all_times) * 1e3), "2d_p95": float(np.percentile(all_times, 95) * 1e3),
                                "3d_median": float(np.median(t3) * 1e3)}

    with open(pl.outdir("s3") / "summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print("S3 summary")
    for k, v in summary.items():
        if k not in ("tracking_paths", "min_tgo_s"):
            print(f"  {k}: {v}")
    return summary


if __name__ == "__main__":
    main()
