"""S2 - Planar (x-z-pitch) control through the thrust gimbal.

Question: can the gimbal steer the vehicle stably with real servo, motor and tracking
lags? How much tracking latency is tolerable? Starting gains for PID and LQR.

Run:  python -m sims.s2_planar
See sims/README_s2.md for the derivation.

Many simulations run side by side: every array has one row per simulation, so a whole
heat map is one call to `simulate`.
"""
import json

import control
import numpy as np

from sims.common import plotting as pl
from sims.common.actuators import DelayLine, servo_rate, servo_rate_max
from sims.common.atmosphere import density, gravity
from sims.common.params import P, sweep

# state columns
X, Z, TH, VX, VZ, Q, DL, TC = range(8)   # column indices (TC = thrust)
NX = 8


def deg(v):
    return np.deg2rad(v)


# ============================================================================ plant
class Plant:
    """Rigid body in the x-z plane with pitch, gimbal servo and motor lag.

    state s = [x, z, theta, vx, vz, q, delta, T]
      theta : body tilt from vertical, + leans the top toward +x            [rad]
      delta : gimbal angle relative to the body, + makes + pitch torque      [rad]
      T     : thrust of the coax pair                                        [N]
    The thrust points at angle phi = theta - delta from vertical and acts at the
    pivot, a distance l below the CoM, so the torque about the CoM is T l sin(delta).
    """

    def __init__(self, n, mass=None, inertia=None, lever=None, servo_lag=None, motor_tau=None,
                 servo_speed=None, ideal_actuators=False, drag=True, backlash=0.0,
                 torque_bias=0.0):
        def arr(v, key):
            v = P(key) if v is None else v
            return np.broadcast_to(np.asarray(v, float), (n,)).copy()
        self.n = n
        self.m = arr(mass, "mass.cap")
        self.I = arr(inertia, "airframe.pitch_inertia")
        self.l = arr(lever, "airframe.lever_arm")
        self.tau_s = arr(servo_lag, "gimbal.servo_lag")
        self.tau_m = arr(motor_tau, "propulsion.motor_tau")
        self.w_s = np.broadcast_to(np.asarray(servo_rate_max(servo_speed), float), (n,)).copy()   # slew [rad/s]
        self.g = gravity()
        self.rho = density(20)
        self.cdx = P("airframe.cd_area_horizontal")
        self.cdz = P("airframe.cd_area_vertical")
        self.ideal = ideal_actuators
        self.drag = drag
        self.F_ext = np.zeros(n)           # external horizontal push [N]
        # gear/linkage play [rad], total width. 0 = ideal (the S2 default). The gimbal angle
        # dl_g only follows the servo horn angle (state DL) once the play is taken up.
        self.backlash = np.broadcast_to(np.asarray(backlash, float), (n,)).copy()
        self.dl_g = None
        # constant pitch torque [N m] from thrust line / CoM not exactly through the pivot (0 = ideal)
        self.M_bias = np.broadcast_to(np.asarray(torque_bias, float), (n,)).copy()

    def rhs(self, s, delta_cmd, T_cmd):
        th, vx, vz, q, dl, T = s[:, TH], s[:, VX], s[:, VZ], s[:, Q], s[:, DL], s[:, TC]
        dl_servo = dl
        if self.dl_g is not None:          # backlash active: forces and torque use the gimbal angle
            dl = self.dl_g
        phi = th - dl                                         # thrust direction from vertical
        Dx = 0.5 * self.rho * self.cdx * vx * np.abs(vx) if self.drag else 0.0
        Dz = 0.5 * self.rho * self.cdz * vz * np.abs(vz) if self.drag else 0.0
        ds = np.empty_like(s)
        ds[:, X] = vx
        ds[:, Z] = vz
        ds[:, TH] = q
        ds[:, VX] = (T * np.sin(phi) - Dx + self.F_ext) / self.m         # F = m a, horizontal
        ds[:, VZ] = (T * np.cos(phi) - self.m * self.g - Dz) / self.m    # F = m a, vertical
        ds[:, Q] = (T * self.l * np.sin(dl) + self.M_bias) / self.I     # torque = I * alpha
        if self.ideal:
            ds[:, DL] = 0.0
            ds[:, TC] = 0.0
        else:
            ds[:, DL] = servo_rate(dl_servo, delta_cmd, self.tau_s, self.w_s)  # lag + slew limit
            ds[:, TC] = (T_cmd - T) / self.tau_m                          # motor lag
        return ds

    def step(self, s, delta_cmd, T_cmd, dt):
        """One RK4 step with the commands held constant (zero-order hold)."""
        if self.ideal:
            s = s.copy()
            s[:, DL], s[:, TC] = delta_cmd, T_cmd
        if np.any(self.backlash > 0):
            # play operator: the gimbal stays put until the horn pushes it from either side
            g0 = s[:, DL] if self.dl_g is None else self.dl_g
            self.dl_g = np.clip(g0, s[:, DL] - self.backlash / 2, s[:, DL] + self.backlash / 2)
        k1 = self.rhs(s, delta_cmd, T_cmd)
        k2 = self.rhs(s + 0.5 * dt * k1, delta_cmd, T_cmd)
        k3 = self.rhs(s + 0.5 * dt * k2, delta_cmd, T_cmd)
        k4 = self.rhs(s + dt * k3, delta_cmd, T_cmd)
        return s + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)


# ============================================================================ linear model
def linear_model(mass=None, inertia=None, lever=None):
    """Hover linearisation. States [x, z, th, vx, vz, q, ix, iz], inputs [delta, dT].

    ix, iz are integrals of the position error (added so the LQR removes steady offsets).
    """
    m = P("mass.cap") if mass is None else mass
    I = P("airframe.pitch_inertia") if inertia is None else inertia
    l = P("airframe.lever_arm") if lever is None else lever
    g = gravity()
    T0 = m * g
    A = np.zeros((8, 8))
    B = np.zeros((8, 2))
    A[0, 3] = 1.0            # x'  = vx
    A[1, 4] = 1.0            # z'  = vz
    A[2, 5] = 1.0            # th' = q
    A[3, 2] = g              # vx' = g*th - g*delta   (thrust T0 tilted by th - delta, T0/m = g)
    B[3, 0] = -g
    B[4, 1] = 1.0 / m        # vz' = dT / m
    B[5, 0] = T0 * l / I     # q'  = T0 l delta / I
    A[6, 0] = 1.0            # ix' = x
    A[7, 1] = 1.0            # iz' = z
    return A, B


def lqr_gain(mass=None, inertia=None, lever=None):
    """LQR with Bryson's rule: Q_ii = 1/(max acceptable state_i)^2, R_jj = 1/(max input_j)^2."""
    A, B = linear_model(mass, inertia, lever)
    m = P("mass.cap") if mass is None else mass
    qmax = [P("control.lqr_x_max"), P("control.lqr_z_max"), P("control.lqr_th_max"), P("control.lqr_vx_max"),
            P("control.lqr_vz_max"), P("control.lqr_q_max"), P("control.lqr_ix_max"), P("control.lqr_iz_max")]
    rmax = [P("control.lqr_delta_max"), P("control.lqr_dT_max") * m * gravity()]
    Q = np.diag(1.0 / np.square(qmax))
    R = np.diag(1.0 / np.square(rmax))
    K, _, E = control.lqr(A, B, Q, R)
    return np.asarray(K), A, B, E


# ============================================================================ controllers
class CascadedPID:
    """ArduPilot-like cascade. Outer (tracking rate): position -> velocity -> accel -> tilt & thrust.
    Inner (400 Hz, IMU): tilt -> pitch rate -> angular accel -> gimbal angle."""

    def __init__(self, n, mass=None):
        self.n = n
        self.m = np.broadcast_to(P("mass.cap") if mass is None else mass, (n,)).astype(float)
        self.I_nom, self.l_nom, self.g = P("airframe.pitch_inertia"), P("airframe.lever_arm"), gravity()
        self.kpx, self.kvx, self.kix = P("control.pid_pos_p"), P("control.pid_vel_p"), P("control.pid_vel_i")
        self.kpz, self.kvz, self.kiz = P("control.pid_posz_p"), P("control.pid_velz_p"), P("control.pid_velz_i")
        self.ka, self.kr, self.kri = P("control.pid_ang_p"), P("control.pid_rate_p"), P("control.pid_rate_i")
        self.th_max, self.q_max = deg(P("control.tilt_max")), P("control.rate_max")
        self.d_max = deg(P("gimbal.limit"))
        self.ivx = np.zeros(n); self.ivz = np.zeros(n); self.iq = np.zeros(n)
        self.th_cmd = np.zeros(n); self.az_cmd = np.zeros(n)

    def outer(self, meas, ref, dt_outer, due):
        """meas: delayed mocap [x, z, vx, vz]; ref: [x, z, vx, vz, ax, az]. Runs only where `due`."""
        x, z, vx, vz = meas.T
        vxc = ref[:, 2] + self.kpx * (ref[:, 0] - x)
        vzc = ref[:, 3] + self.kpz * (ref[:, 1] - z)
        ivx = self.ivx + (vxc - vx) * dt_outer
        ivz = self.ivz + (vzc - vz) * dt_outer
        ax = ref[:, 4] + self.kvx * (vxc - vx) + self.kix * ivx
        az = ref[:, 5] + self.kvz * (vzc - vz) + self.kiz * ivz
        th = np.clip(np.arctan2(ax, self.g + az), -self.th_max, self.th_max)
        self.ivx = np.where(due, ivx, self.ivx)
        self.ivz = np.where(due, ivz, self.ivz)
        self.th_cmd = np.where(due, th, self.th_cmd)
        self.az_cmd = np.where(due, az, self.az_cmd)

    def inner(self, imu, dt, T_lo, T_hi):
        """imu: [theta, q] from the flight controller (fresh, 400 Hz). Returns (delta_cmd, T_cmd)."""
        th, q = imu.T
        T_cmd = np.clip(self.m * (self.g + self.az_cmd) / np.cos(th), T_lo, T_hi)
        q_cmd = np.clip(self.ka * (self.th_cmd - th), -self.q_max, self.q_max)
        self.iq += (q_cmd - q) * dt
        alpha = self.kr * (q_cmd - q) + self.kri * self.iq
        # moment model: T l sin(delta) = I alpha  ->  delta = asin(I alpha / (T l)) with nominal I, l
        sin_d = np.clip(self.I_nom * alpha / (T_cmd * self.l_nom), -np.sin(self.d_max), np.sin(self.d_max))
        return np.arcsin(sin_d), T_cmd


class LQRController:
    """Full-state LQR on the hover linearisation, run at the 400 Hz inner rate.

    Position/velocity come from the latest (delayed, held) mocap sample, theta and q from the IMU.
    u = u_ff - K (s - s_ref); the position error fed in is clipped to +/- err_clip (like a leash).
    """

    def __init__(self, n, mass=None, K=None):
        self.n = n
        self.m = np.broadcast_to(P("mass.cap") if mass is None else mass, (n,)).astype(float)
        self.K = lqr_gain()[0] if K is None else K
        self.g = gravity()
        self.d_max = deg(P("gimbal.limit"))
        self.clip = P("control.lqr_err_clip")
        self.ix = np.zeros(n); self.iz = np.zeros(n)
        self.meas = None

    def outer(self, meas, ref, dt_outer, due):
        self.meas = meas if self.meas is None else np.where(due[:, None], meas, self.meas)

    def inner(self, imu, dt, T_lo, T_hi, ref):
        x, z, vx, vz = self.meas.T
        th, q = imu.T
        ex_raw, ez_raw = x - ref[:, 0], z - ref[:, 1]
        ex = np.clip(ex_raw, -self.clip, self.clip)
        ez = np.clip(ez_raw, -self.clip, self.clip)
        # anti-windup: only integrate once the error is inside the clip (no wind-up during big moves)
        self.ix += np.where(np.abs(ex_raw) < self.clip, ex, 0.0) * dt
        self.iz += np.where(np.abs(ez_raw) < self.clip, ez, 0.0) * dt
        th_ref = np.arctan2(ref[:, 4], self.g + ref[:, 5])           # feed-forward tilt for the planned accel
        err = np.stack([ex, ez, th - th_ref, vx - ref[:, 2], vz - ref[:, 3], q, self.ix, self.iz], axis=1)
        u = -err @ self.K.T
        delta = np.clip(u[:, 0], -self.d_max, self.d_max)
        T_ff = self.m * np.hypot(ref[:, 4], self.g + ref[:, 5])
        T_cmd = np.clip(T_ff + u[:, 1], T_lo, T_hi)
        return delta, T_cmd


# ============================================================================ simulation
def thrust_limits(mass):
    """Thrust range from S1 at end of pack, 20 C, with the control reserve."""
    from sims.common.battery import Battery
    from sims.common.thrust import ThrustMap
    bat = Battery()
    T_max, _, _ = bat.full_throttle(bat.v_end, ThrustMap(), density(20))
    T_hi = (1 - P("propulsion.control_reserve_fraction")) * T_max
    T_lo = P("propulsion.thrust_min_fraction") * T_max
    return T_lo * np.ones_like(mass), T_hi * np.ones_like(mass)


def simulate(controller, n, t_end, ref_fn, s0=None, latency=None, track_rate=None, noise=True,
             push=None, seed=None, plant_kw=None, stop_on_floor=False, log_every=4,
             deadband=0.0, noise_pos=None, noise_vel=None, gust_std=0.0, gust_tau=1.0, common_random=False):
    """Run n simulations side by side.

    ref_fn(t) -> (n, 6) array [x, z, vx, vz, ax, az] reference
    controller : "pid" | "lqr" | (callable n -> controller object)
    push       : (force N, t_start, duration) horizontal push
    Returns dict of logged arrays (time first axis).
    """
    plant_kw = plant_kw or {}
    plant = Plant(n, **plant_kw)
    dt = 1.0 / P("control.inner_rate")
    lat = np.broadcast_to(np.asarray(P("tracking.latency") if latency is None else latency, float), (n,))
    rate = np.broadcast_to(np.asarray(P("tracking.rate") if track_rate is None else track_rate, float), (n,))
    lat_steps = np.round(lat / dt).astype(int)
    pwm_period = 1.0 / P("gimbal.pwm_rate")
    rng = np.random.default_rng(P("s2_scenarios.seed") if seed is None else seed)
    sp = np.broadcast_to(np.asarray(P("tracking.noise_pos") if noise_pos is None else noise_pos, float), (n,))
    sv = np.broadcast_to(np.asarray(P("tracking.noise_vel") if noise_vel is None else noise_vel, float), (n,))
    sa, sr = P("tracking.imu_noise_angle"), P("tracking.imu_noise_rate")
    if not noise:
        sp, sv, sa, sr = 0.0 * sp, 0.0 * sv, 0.0, 0.0
    db = np.broadcast_to(np.asarray(deadband, float), (n,))      # servo deadband [rad], total width
    gust = np.zeros(n)          # room-air gust force [N], a random walk that forgets itself (Ornstein-Uhlenbeck)

    if controller == "pid":
        ctl = CascadedPID(n, plant.m)
    elif controller == "lqr":
        ctl = LQRController(n, plant.m)
    else:
        ctl = controller(n)
    T_lo, T_hi = thrust_limits(plant.m)

    s = np.zeros((n, NX)) if s0 is None else np.array(s0, float)
    if s0 is None:
        r0 = ref_fn(0.0)
        s[:, X], s[:, Z] = r0[:, 0], r0[:, 1]
    s[:, TC] = np.where(s[:, TC] == 0, plant.m * plant.g, s[:, TC])

    steps = int(round(t_end / dt))
    hist = DelayLine(n, NX, lat_steps.max())
    delta_held = s[:, DL].copy()
    next_pwm = 0.0
    next_track = np.zeros(n)
    log = {k: [] for k in ("t", "x", "z", "th", "dl", "T", "dl_cmd", "xr", "zr")}
    landed = np.zeros(n, bool)
    land_x = np.full(n, np.nan)
    land_t = np.full(n, np.nan)
    if push is None:
        push = (0.0, 0.0, 0.0)

    for k in range(steps):
        t = k * dt
        hist.push(k, s)
        ref = ref_fn(t)
        # --- mocap sample (delayed, sampled at the tracking rate, noisy) -> outer loop
        due = t + 1e-12 >= next_track
        next_track = np.where(due, next_track + 1.0 / rate, next_track)
        old = hist.read(k, lat_steps)
        meas = np.stack([old[:, X], old[:, Z], old[:, VX], old[:, VZ]], axis=1)
        meas = meas + rng.normal(0, 1, (1 if common_random else n, 4)) * np.stack([sp, sp, sv, sv], axis=1)
        ctl.outer(meas, ref, 1.0 / rate, due)
        # --- IMU (fresh) -> inner loop at 400 Hz
        imu = np.stack([s[:, TH], s[:, Q]], axis=1) + rng.normal(0, 1, (1 if common_random else n, 2)) * np.array([sa, sr])
        if isinstance(ctl, LQRController):
            d_cmd, T_cmd = ctl.inner(imu, dt, T_lo, T_hi, ref)
        else:
            d_cmd, T_cmd = ctl.inner(imu, dt, T_lo, T_hi)
        # --- servo PWM frame: the servo only sees a new command every 20 ms
        if t + 1e-12 >= next_pwm:
            # servo deadband: the servo ignores a new pulse width closer than db/2 to its current target
            delta_held = np.where(np.abs(d_cmd - delta_held) > db / 2, d_cmd, delta_held)
            next_pwm += pwm_period
        if np.any(gust_std):
            gust += -gust / gust_tau * dt + gust_std * np.sqrt(2 * dt / gust_tau) * rng.normal(0, 1, 1 if common_random else n)
        plant.F_ext[:] = (push[0] if push[1] <= t < push[1] + push[2] else 0.0) + gust
        s_new = plant.step(s, delta_held, T_cmd, dt)
        if stop_on_floor:
            hit = (~landed) & (s_new[:, Z] <= 0.0) & (t > 0.05)
            land_x = np.where(hit, s_new[:, X], land_x)
            land_t = np.where(hit, t + dt, land_t)
            landed |= hit
            s_new[landed] = s[landed]         # freeze landed vehicles
            s_new[landed, VX:Q + 1] = 0.0
        s = s_new
        if k % log_every == 0:
            log["t"].append(t)
            for key, col in (("x", X), ("z", Z), ("th", TH), ("dl", DL), ("T", TC)):
                log[key].append(s[:, col].copy())
            log["dl_cmd"].append(delta_held.copy())
            log["xr"].append(ref[:, 0].copy())
            log["zr"].append(ref[:, 1].copy())
        if np.all(np.abs(s[:, X]) > 50):
            break
    out = {k: np.array(v) for k, v in log.items()}
    out["final"] = s
    out["land_x"], out["land_t"], out["landed"] = land_x, land_t, landed
    return out


# ============================================================================ scenarios & metrics
def step_ref(n, size=None, height=None):
    size = P("s2_scenarios.step_size") if size is None else size
    h = P("s2_scenarios.hover_height") if height is None else height
    r = np.zeros((n, 6))
    r[:, 0], r[:, 1] = size, h

    def f(t):
        return r
    s0 = np.zeros((n, NX))
    s0[:, Z] = h
    return f, s0


def step_metrics(out, size=None):
    """Overshoot fraction, pass/fail (stable and overshoot <= limit), max |delta|, IAE."""
    size = P("s2_scenarios.step_size") if size is None else size
    x = out["x"]
    t = out["t"]
    finite = np.all(np.isfinite(x), axis=0)
    xs = np.where(np.isfinite(x), x, 1e3)
    overshoot = (xs.max(axis=0) - size) / size
    final_err = np.abs(xs[-1] - size)
    diverged = (np.abs(xs - size).max(axis=0) > P("s2_scenarios.diverge_x")) | ~finite
    tail = t > t[-1] - 1.0
    wobble = np.ptp(xs[tail], axis=0)
    unstable = diverged | (final_err > P("s2_scenarios.settle_tol")) | (wobble > P("s2_scenarios.settle_tol"))
    ok = (~unstable) & (overshoot <= P("s2_scenarios.overshoot_max"))
    dt = t[1] - t[0]
    iae = np.sum(np.abs(xs - size), axis=0) * dt
    return dict(overshoot=overshoot, ok=ok, unstable=unstable, dmax=np.abs(out["dl"]).max(axis=0), iae=iae)


def run_step(controller, n=1, **kw):
    f, s0 = step_ref(n)
    return simulate(controller, n, P("s2_scenarios.step_duration"), f, s0=s0, **kw)


# ============================================================================ main: plots
def heat(ax, xs, ys, overshoot_pct, ok, unstable):
    """Blue = passing (darker = more overshoot); light grey = stable but > 20 %; dark grey = unstable."""
    from matplotlib.colors import ListedColormap
    ax.grid(False)
    im = ax.pcolormesh(xs, ys, np.where(ok, np.clip(overshoot_pct, 0, 20), np.nan), cmap="Blues", vmin=0, vmax=20,
                       shading="nearest")
    cat = np.where(unstable, 1.0, np.where(~ok, 0.0, np.nan))
    ax.pcolormesh(xs, ys, cat, cmap=ListedColormap(["#c8c8c8", "#6e6e6e"]), vmin=0, vmax=1, shading="nearest")
    return im


def max_tolerated(lat_ax, ok):
    """For each column, the largest latency such that every latency up to it passes."""
    out = []
    for j in range(ok.shape[1]):
        col = ok[:, j]
        out.append(np.nan if not col[0] else lat_ax[np.argmin(col) - 1] if not col.all() else lat_ax[-1])
    return np.array(out)


def main():
    pl.setup()
    import matplotlib.pyplot as plt
    d_lim = P("gimbal.limit")
    summary = {}
    K, A, B, E = lqr_gain()
    summary["lqr_K"] = K.tolist()
    summary["lqr_closed_loop_poles"] = [complex(e) for e in E]
    T0 = P("mass.cap") * gravity()
    summary["moment_at_10deg_Nm"] = T0 * P("airframe.lever_arm") * np.sin(deg(d_lim))

    # ---------------------------------------------------------------- 1 m sideways step
    fig, axs = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
    for ci, c in enumerate(("pid", "lqr")):
        o = run_step(c)
        m = step_metrics(o)
        lab = "cascaded PID" if c == "pid" else "LQR"
        axs[0].plot(o["t"], o["x"][:, 0], color=pl.C[ci], label=f"{lab}: overshoot {m['overshoot'][0]:.0%}")
        axs[1].plot(o["t"], np.rad2deg(o["th"][:, 0]), color=pl.C[ci], label=lab)
        axs[2].plot(o["t"], np.rad2deg(o["dl"][:, 0]), color=pl.C[ci], label=lab)
        summary[f"step_{c}"] = {"overshoot": float(m["overshoot"][0]), "max_delta_deg": float(np.rad2deg(m["dmax"][0])),
                                "z_dev_max_m": float(np.abs(o["z"][:, 0] - P("s2_scenarios.hover_height")).max())}
    axs[0].plot(o["t"], o["xr"][:, 0], color=pl.INK2, ls=":", lw=1, label="reference")
    for sgn in (1, -1):
        axs[2].axhline(sgn * d_lim, color=pl.LIMIT, lw=1.2)
    axs[2].text(0.1, d_lim - 1.8, "gimbal limit +/-10 deg", color=pl.LIMIT, fontsize=8)
    axs[0].set(ylabel="x [m]", title="1 m sideways step at 1 m altitude (nominal lags, 50 ms latency, 90 Hz)")
    axs[1].set(ylabel="Body tilt theta [deg]")
    axs[2].set(ylabel="Gimbal angle delta [deg]", xlabel="Time [s]", ylim=(-d_lim * 1.25, d_lim * 1.25))
    axs[0].legend(fontsize=8); axs[1].legend(fontsize=8)
    pl.save(fig, "s2", "step_response.png")

    # ---------------------------------------------------------------- push recovery
    F, dur = P("s2_scenarios.push_force"), P("s2_scenarios.push_time")
    t_push, t_sim = P("s2_scenarios.push_start"), P("s2_scenarios.push_sim_time")
    fig, axs = plt.subplots(3, 1, figsize=(8, 7.5), sharex=True)
    for ci, c in enumerate(("pid", "lqr")):
        f, s0 = step_ref(1, size=0.0)
        o = simulate(c, 1, t_sim, f, s0=s0, push=(F, t_push, dur))
        lab = "cascaded PID" if c == "pid" else "LQR"
        axs[0].plot(o["t"], o["x"][:, 0] * 100, color=pl.C[ci], label=lab)
        axs[1].plot(o["t"], np.rad2deg(o["th"][:, 0]), color=pl.C[ci])
        axs[2].plot(o["t"], np.rad2deg(o["dl"][:, 0]), color=pl.C[ci])
        summary[f"push_{c}"] = {"max_drift_cm": float(np.abs(o["x"][:, 0]).max() * 100),
                                "max_delta_deg": float(np.rad2deg(np.abs(o["dl"][:, 0]).max()))}
    for a in axs:
        a.axvspan(t_push, t_push + dur, color=pl.GRID)
    for sgn in (1, -1):
        axs[2].axhline(sgn * d_lim, color=pl.LIMIT, lw=1.2)
    axs[0].set(ylabel="x drift [cm]", title=f"Push recovery: {F:.0f} N sideways for {dur * 1e3:.0f} ms (grey band)")
    axs[1].set(ylabel="Body tilt theta [deg]")
    axs[2].set(ylabel="Gimbal angle delta [deg]", xlabel="Time [s]", ylim=(-d_lim * 1.25, d_lim * 1.25))
    axs[0].legend(fontsize=8)
    pl.save(fig, "s2", "push_recovery.png")

    # ---------------------------------------------------------------- latency x servo-lag heat maps
    lat_ax = np.linspace(*P("s2_scenarios.heat_latency"), 31)
    lag_ax = np.linspace(*P("s2_scenarios.heat_servo_lag"), 8)
    LL, SL = np.meshgrid(lat_ax, lag_ax, indexing="ij")
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    for ai, c in enumerate(("pid", "lqr")):
        o = run_step(c, n=LL.size, latency=LL.ravel(), plant_kw={"servo_lag": SL.ravel()},
                     track_rate=P("s2_scenarios.heat_rate"))
        m = step_metrics(o)
        ok = m["ok"].reshape(LL.shape)
        unst = m["unstable"].reshape(LL.shape)
        im = heat(axs[ai], lag_ax * 1e3, lat_ax * 1e3, m["overshoot"].reshape(LL.shape) * 100, ok, unst)
        tol = max_tolerated(lat_ax, ok)
        axs[ai].plot(lag_ax * 1e3, tol * 1e3, "o-", color=pl.C[1], lw=1.5, ms=4, label="max tolerated latency")
        lo, hi = sweep("tracking.latency"); slo, shi = sweep("gimbal.servo_lag")
        axs[ai].add_patch(plt.Rectangle((slo * 1e3, lo * 1e3), (shi - slo) * 1e3, (hi - lo) * 1e3, fill=False,
                                        ec=pl.INK, lw=1.2, ls="--"))
        axs[ai].text(slo * 1e3, lo * 1e3 - 12, "expected range", fontsize=8, color=pl.INK)
        axs[ai].set(xlabel="Servo extra lag [ms]", title=("Cascaded PID" if c == "pid" else "LQR")
                    + f": 1 m step, {P('s2_scenarios.heat_rate')} Hz tracking")
        axs[ai].legend(loc="upper right", fontsize=8, frameon=True)
        summary[f"max_latency_ms_{c}"] = {f"{lag * 1e3:.0f}ms_servo": float(v * 1e3) for lag, v in zip(lag_ax, tol)}
    axs[0].set_ylabel("Tracking latency [ms]")
    cb = fig.colorbar(im, ax=axs, shrink=0.85)
    cb.set_label("Overshoot [%] (light grey > 20 %, dark grey unstable)")
    pl.save(fig, "s2", "latency_heatmap.png")

    # ---------------------------------------------------------------- inertia x lever arm map (fixed nominal gains)
    I_ax = np.linspace(*sweep("airframe.pitch_inertia"), 9)
    l_ax = np.linspace(*sweep("airframe.lever_arm"), 9)
    II, LV = np.meshgrid(I_ax, l_ax, indexing="ij")
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5))
    for ai, c in enumerate(("pid", "lqr")):
        o = run_step(c, n=II.size, plant_kw={"inertia": II.ravel(), "lever": LV.ravel()})
        m = step_metrics(o)
        ok = m["ok"].reshape(II.shape)
        im = heat(axs[0, ai], l_ax * 100, I_ax * 1e3, m["overshoot"].reshape(II.shape) * 100, ok,
                  m["unstable"].reshape(II.shape))
        axs[0, ai].plot(P("airframe.lever_arm") * 100, P("airframe.pitch_inertia") * 1e3, "*", ms=14, color=pl.C[1])
        axs[0, ai].set(xlabel="Lever arm CoM-pivot l [cm]", ylabel="Pitch inertia I [g m^2]",
                       title=("Cascaded PID" if c == "pid" else "LQR") + ": step overshoot [%]")
        dm = (np.rad2deg(m["dmax"]) / d_lim * 100).reshape(II.shape)
        axs[1, ai].grid(False)
        im2 = axs[1, ai].pcolormesh(l_ax * 100, I_ax * 1e3, dm, cmap="Blues", vmin=0, vmax=100, shading="nearest")
        axs[1, ai].plot(P("airframe.lever_arm") * 100, P("airframe.pitch_inertia") * 1e3, "*", ms=14, color=pl.C[1])
        axs[1, ai].set(xlabel="Lever arm CoM-pivot l [cm]", ylabel="Pitch inertia I [g m^2]",
                       title=("Cascaded PID" if c == "pid" else "LQR") + ": peak |delta| during step [% of 10 deg]")
        summary[f"inertia_lever_pass_fraction_{c}"] = float(ok.mean())
        summary[f"inertia_lever_fail_points_{c}"] = [(float(i), float(l)) for i, l in zip(II[~ok], LV[~ok])]
    fig.colorbar(im, ax=axs[0, :], shrink=0.85).set_label("Overshoot [%]")
    fig.colorbar(im2, ax=axs[1, :], shrink=0.85).set_label("Peak |delta| / limit [%]")
    pl.save(fig, "s2", "inertia_lever_map.png")

    # ---------------------------------------------------------------- how close delta gets to the limit
    cases = []
    lo_I, hi_I = sweep("airframe.pitch_inertia"); lo_l, hi_l = sweep("airframe.lever_arm")
    corners = {"nominal": {}, "heavy I, short l": {"inertia": hi_I, "lever": lo_l},
               "slow servo 40 ms": {"servo_lag": sweep("gimbal.servo_lag")[1]},
               "slow motor 120 ms": {"motor_tau": sweep("propulsion.motor_tau")[1]}}
    for c in ("pid", "lqr"):
        for name, kw in corners.items():
            o = run_step(c, plant_kw=kw)
            cases.append((c, "1 m step, " + name, float(np.rad2deg(np.abs(o["dl"]).max()))))
        f, s0 = step_ref(1, size=0.0)
        o = simulate(c, 1, t_sim, f, s0=s0, push=(F, t_push, dur))
        cases.append((c, "2 N push, nominal", float(np.rad2deg(np.abs(o["dl"]).max()))))
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    names = [n for c, n, v in cases if c == "pid"]
    yy = np.arange(len(names))
    for ci, c in enumerate(("pid", "lqr")):
        vals = [v for cc, n, v in cases if cc == c]
        ax.barh(yy + (0.2 if ci == 0 else -0.2), vals, height=0.38, color=pl.C[ci],
                label="cascaded PID" if c == "pid" else "LQR")
    ax.axvline(d_lim, color=pl.LIMIT, lw=1.5)
    ax.text(d_lim - 0.1, -0.55, "10 deg limit", color=pl.LIMIT, ha="right", fontsize=8)
    ax.set_yticks(yy, names)
    ax.invert_yaxis()
    ax.set(xlabel="Peak |gimbal angle| [deg]", title="How close the gimbal gets to its +/-10 deg stop", xlim=(0, d_lim * 1.15))
    ax.legend(loc="lower right", fontsize=8)
    pl.save(fig, "s2", "gimbal_usage.png")
    summary["gimbal_usage_deg"] = cases

    with open(pl.outdir("s2") / "summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print("S2 summary")
    for k, v in summary.items():
        print(f"  {k}: {v}")
    return summary


if __name__ == "__main__":
    main()
