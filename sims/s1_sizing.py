"""S1 - Sizing and vertical (1-D) flight.

Question: does the coax pair lift 750 g with T/W >= 1.7 at end of pack in Sabaneta,
how long does it fly, and how much do altitude, battery sag and ground effect matter?

Run:  python -m sims.s1_sizing
See sims/README_s1.md for the derivation (forces -> F = m a -> state equations).
"""
import json

import numpy as np
from scipy.integrate import solve_ivp

from sims.common import plotting as pl
from sims.common.atmosphere import density, gravity
from sims.common.battery import Battery
from sims.common.params import P, _load, sweep
from sims.common.thrust import ThrustMap, ground_effect_ratio

TEMPS = (20, 24)


# ----------------------------------------------------------------------------- sizing
def tw_at(mass, temp_c, ocv, r_internal=None, derate=1.0):
    """Thrust-to-weight at full throttle with sag, at open-circuit pack voltage ocv."""
    tm, bat = ThrustMap(), Battery(r_internal)
    T_max, V, I = bat.full_throttle(ocv, tm, density(temp_c))
    return derate * T_max / (mass * gravity()), V, I


def tw_limit_mass(temp_c, r_internal=None, derate=1.0):
    """Largest mass [kg] that still has T/W = tw_min at end-of-pack voltage."""
    bat = Battery(r_internal)
    T_max, _, _ = bat.full_throttle(bat.v_end, ThrustMap(), density(temp_c))
    return derate * T_max / (P("mass.tw_min") * gravity())


def mass_budget():
    comps = _load()["mass"]["components"]
    rows = [(k, v["value"], v["status"]) for k, v in comps.items()]
    total = sum(r[1] for r in rows)
    return rows, total, P("mass.cap") - total


def hover_point(mass, temp_c, soc, r_internal=None, power_scale=1.0):
    """Hover throttle u, current I and terminal voltage V at state of charge soc."""
    tm, bat = ThrustMap(), Battery(r_internal)
    rho = density(temp_c)
    W = mass * gravity()
    P_el = power_scale * tm.power(W, bat.v_full, rho)     # independent of V when n = 2
    V = bat.v_terminal_for_power(bat.ocv(soc), P_el)
    return tm.throttle_for(W, V, rho), P_el / V, V


def flight_time(mass, temp_c, r_internal=None, power_scale=1.0):
    """Hover time [s] from full to the usable-capacity limit.

    dSoC/dt = -I / C  ->  t = C * integral( dSoC / I(SoC) ), with I = P / V_term(SoC).
    """
    bat = Battery(r_internal)
    soc = np.linspace(1.0 - P("battery.usable_fraction"), 1.0, 400)
    inv_I = np.array([1.0 / hover_point(mass, temp_c, s, r_internal, power_scale)[1] for s in soc])
    return bat.capacity_As * np.trapezoid(inv_I, soc)


def parts_list_power_scale(temp_c=20):
    """Factor that makes the model's hover current match the parts-list 19 A at 14.8 V, 750 g."""
    tm = ThrustMap()
    W = P("mass.cap") * gravity()
    V_pl = P("propulsion.hover_current_parts_list_voltage")
    I_model = tm.power(W, V_pl, density(temp_c)) / V_pl
    return P("propulsion.hover_current_parts_list") / I_model


# ----------------------------------------------------------------------------- 1-D flight
def min_jerk(t, t0, t1, a, b):
    """Smooth 5th-order move from a to b between t0 and t1; returns (pos, vel, acc)."""
    T = t1 - t0
    s = np.clip((t - t0) / T, 0.0, 1.0)
    h = b - a
    pos = a + h * (10 * s**3 - 15 * s**4 + 6 * s**5)
    inside = 0.0 < s < 1.0
    vel = h * (30 * s**2 - 60 * s**3 + 30 * s**4) / T if inside else 0.0
    acc = h * (60 * s - 180 * s**2 + 120 * s**3) / T**2 if inside else 0.0
    return pos, vel, acc


def hop_reference(t):
    """Climb to hop height, hover, descend to the flare height, then sink at land speed.

    The last phase blends the sink rate smoothly from 0 to land_speed over land_blend seconds
    (a velocity step would make the PID overshoot the sink rate just before touchdown).
    """
    H = P("control.s1_hop_height")
    tc, th, td = P("control.s1_climb_time"), P("control.s1_hover_time"), P("control.s1_descent_time")
    zf, vl, tb = P("control.s1_flare_height"), P("control.s1_land_speed"), P("control.s1_land_blend")
    t1, t2, t3 = tc, tc + th, tc + th + td
    if t < t1:
        return min_jerk(t, 0.0, t1, 0.0, H)
    if t < t2:
        return H, 0.0, 0.0
    if t < t3:
        return min_jerk(t, t2, t3, H, zf)
    s = min((t - t3) / tb, 1.0)                       # blend fraction 0..1
    dist = vl * tb * (2.5 * s**4 - 3 * s**5 + s**6) + vl * max(t - t3 - tb, 0.0)
    vel = vl * (10 * s**3 - 15 * s**4 + 6 * s**5)
    acc = vl * (30 * s**2 - 60 * s**3 + 30 * s**4) / tb if s < 1.0 else 0.0
    return zf - dist, -vel, -acc


class Hop:
    """1-D vehicle: state y = [z, vz, w, iz, q_used].

    z      height of the vehicle above its landed position [m]
    vz     vertical velocity [m/s]
    w      actual normalised rotor speed (lags the throttle command) [-]
    iz     integral of height error [m*s]
    q_used charge taken from the pack [A*s]
    """

    def __init__(self, mass=None, temp_c=20, motor_tau=None, r_internal=None,
                 ground_effect=True, motors_off=False, drag=True, soc0=1.0, ref=hop_reference):
        self.m = P("mass.cap") if mass is None else mass
        self.g = gravity()
        self.rho = density(temp_c)
        self.tau = P("propulsion.motor_tau") if motor_tau is None else motor_tau
        self.tm, self.bat = ThrustMap(), Battery(r_internal)
        assert self.tm.n == 2.0, "closed-form sag below assumes T ~ V^2"
        self.ge, self.off, self.drag = ground_effect, motors_off, drag
        self.soc0 = soc0
        self.ref = ref
        self.kp, self.kd, self.ki = P("control.s1_kp"), P("control.s1_kd"), P("control.s1_ki")
        self.CdA = P("airframe.cd_area_vertical")
        self.h_prop = P("airframe.prop_height_landed")
        self.R = P("propulsion.prop_radius")
        self.min_zr_used = np.inf          # smallest z/R at which ground effect was evaluated

    def terminal_voltage(self, ocv, w):
        """V = OCV - R*I with I = P_max(V) * w^3 / V and P_max ~ V^3  ->  a V^2 + V - OCV = 0."""
        a = self.bat.R * w**3 * self.tm.P_max_ref * (self.rho / self.tm.rho_ref) / self.tm.V_ref**3
        if a <= 0:
            return ocv
        return (-1.0 + np.sqrt(1.0 + 4.0 * a * ocv)) / (2.0 * a)

    def outputs(self, t, y):
        z, vz, w, iz, q = y
        soc = self.soc0 - q / self.bat.capacity_As
        ocv = self.bat.ocv(soc)
        V = self.terminal_voltage(ocv, w)
        T_max = self.tm.t_max(V, self.rho)
        ge_ratio = 1.0
        if self.ge:
            ge_ratio, zr = ground_effect_ratio(z + self.h_prop, self.R)
            self.min_zr_used = min(self.min_zr_used, float(zr))
        T = w**2 * T_max * ge_ratio
        I = self.tm.p_max(V, self.rho) * w**3 / V
        # controller: PID on height with feed-forward of the reference acceleration
        z_r, vz_r, az_r = self.ref(t)
        a_cmd = az_r + self.kp * (z_r - z) + self.kd * (vz_r - vz) + self.ki * iz
        T_cmd = self.m * (self.g + a_cmd)
        T_lo = P("propulsion.thrust_min_fraction") * T_max
        T_cmd = float(np.clip(T_cmd, T_lo, T_max))
        u_cmd = 0.0 if self.off else np.sqrt(T_cmd / T_max)    # ArduPilot-style voltage compensation
        return dict(T=T, V=V, I=I, u_cmd=u_cmd, z_ref=z_r, soc=soc, ge=ge_ratio)

    def rhs(self, t, y):
        z, vz, w, iz, q = y
        o = self.outputs(t, y)
        D = 0.5 * self.rho * self.CdA * vz * abs(vz) if self.drag else 0.0
        az = (o["T"] - self.m * self.g - D) / self.m          # F = m a
        if z <= 0.0 and vz <= 0.0 and az < 0.0:               # sitting on the floor: floor pushes back
            az = 0.0
        dw = (o["u_cmd"] - w) / self.tau                       # first-order motor lag
        return [vz, az, dw, o["z_ref"] - z, o["I"]]

    def run(self, t_end, max_step=None, z0=0.0, w0=None, stop_at_touchdown=True, t_eval=None):
        if w0 is None:
            w0 = 0.0 if self.off else np.sqrt(P("propulsion.thrust_min_fraction"))
        max_step = P("control.s1_max_step") if max_step is None else max_step

        def touchdown(t, y):
            return y[0] + 1e-4
        touchdown.terminal = stop_at_touchdown
        touchdown.direction = -1
        sol = solve_ivp(self.rhs, (0.0, t_end), [z0, 0.0, w0, 0.0, 0.0], max_step=max_step,
                        events=touchdown, t_eval=t_eval, rtol=1e-8, atol=1e-10)
        out = {k: np.array([self.outputs(t, y)[k] for t, y in zip(sol.t, sol.y.T)])
               for k in ("T", "V", "I", "u_cmd", "z_ref", "ge")}
        td = sol.t_events[0]
        td_v = sol.y_events[0][0][1] if len(td) else np.nan
        return sol, out, (td[0] if len(td) else np.nan), td_v


def hop_duration():
    return (P("control.s1_climb_time") + P("control.s1_hover_time") + P("control.s1_descent_time")
            + P("control.s1_flare_height") / P("control.s1_land_speed") + 3.0)


# ----------------------------------------------------------------------------- plots
def main():
    pl.setup()
    import matplotlib.pyplot as plt
    g = gravity()
    masses = np.linspace(*sweep("mass.cap"), 31)
    r_lo, r_hi = sweep("battery.r_internal")
    bat = Battery()
    summary = {}

    # 1) T/W vs mass
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    styles = {"full": "-", "end": "--"}
    for ci, tc in enumerate(TEMPS):
        for state, ocv in (("full", bat.v_full), ("end", bat.v_end)):
            tw = np.array([tw_at(m, tc, ocv)[0] for m in masses])
            lo = np.array([tw_at(m, tc, ocv, r_hi)[0] for m in masses])
            hi = np.array([tw_at(m, tc, ocv, r_lo)[0] for m in masses])
            ax.fill_between(masses * 1e3, lo, hi, color=pl.C[ci], alpha=0.12, lw=0)
            ax.plot(masses * 1e3, tw, styles[state], color=pl.C[ci],
                    label=f"{tc} C, {'full pack 4.2 V/cell' if state == 'full' else 'end of pack 3.5 V/cell'}")
    ax.axhline(P("mass.tw_min"), color=pl.LIMIT, lw=1.5)
    ax.text(masses[-1] * 1e3, P("mass.tw_min") + 0.03, "T/W = 1.7 rule", color=pl.LIMIT, ha="right")
    ax.axvline(P("mass.cap") * 1e3, color=pl.INK2, lw=1, ls=":")
    ax.text(P("mass.cap") * 1e3 + 4, 3.45, "750 g cap", color=pl.INK2)
    ax.set(xlabel="All-up mass [g]", ylabel="Thrust / weight [-]",
           title="Max thrust/weight with battery sag, Sabaneta 1550 m (band: R = 10-20 mOhm)")
    ax.legend(loc="upper right", fontsize=8)
    pl.save(fig, "s1", "tw_vs_mass.png")

    for tc in TEMPS:
        summary[f"tw_end_750g_{tc}C"] = tw_at(P("mass.cap"), tc, bat.v_end)[0]
        summary[f"tw_full_750g_{tc}C"] = tw_at(P("mass.cap"), tc, bat.v_full)[0]
        summary[f"limit_mass_g_{tc}C"] = tw_limit_mass(tc) * 1e3
        summary[f"limit_mass_g_{tc}C_R20"] = tw_limit_mass(tc, r_hi) * 1e3
    T_end, V_end, I_end = bat.full_throttle(bat.v_end, ThrustMap(), density(24))
    summary["end_pack_full_throttle_24C"] = {"T_gf": T_end / P("environment.standard_gravity") * 1e3,
                                             "V": V_end, "I": I_end}
    # thrust derate that would put the 1.7 limit exactly at 750 g (worst case 24 C, R = 20 mOhm)
    summary["derate_for_750g_limit"] = P("mass.cap") / tw_limit_mass(24, r_hi)

    # 1b) sensitivity: limit mass vs derate on the maker/coax thrust
    fig, ax = plt.subplots(figsize=(6.5, 4))
    der = np.linspace(0.6, 1.0, 41)
    for ci, tc in enumerate(TEMPS):
        ax.plot(der, [tw_limit_mass(tc, r_hi, d) * 1e3 for d in der], color=pl.C[ci], label=f"{tc} C, R = 20 mOhm")
    ax.axhline(P("mass.cap") * 1e3, color=pl.INK2, ls=":", lw=1)
    ax.axvline(summary["derate_for_750g_limit"], color=pl.LIMIT, lw=1)
    ax.text(summary["derate_for_750g_limit"] + 0.005, 1050,
            f"750 g needs real thrust\n>= {summary['derate_for_750g_limit']:.2f} x model", color=pl.LIMIT, fontsize=8)
    ax.set(xlabel="Real thrust / modelled thrust (maker table x 1.6 coax) [-]",
           ylabel="Max mass with T/W = 1.7 at end of pack [g]", title="How much thrust margin the 750 g cap hides")
    ax.legend()
    pl.save(fig, "s1", "tw_limit_vs_derate.png")

    # 2) mass budget table
    rows, total, left = mass_budget()
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.axis("off")
    cell = [[k.replace("_", " "), f"{v * 1e3:.1f}", s] for k, v, s in rows]
    cell += [["TOTAL (estimated)", f"{total * 1e3:.1f}", ""], ["left under 750 g cap", f"{left * 1e3:.1f}", ""]]
    tab = ax.table(cellText=cell, colLabels=["Component", "Mass [g]", "Status"], loc="center", cellLoc="left")
    tab.auto_set_font_size(False)
    tab.set_fontsize(9)
    tab.scale(1, 1.25)
    for (r, c), cobj in tab.get_celld().items():
        if r == 0 or r >= len(rows) + 1:
            cobj.set_text_props(weight="bold")
    ax.set_title("Mass budget (estimates until weighed)")
    pl.save(fig, "s1", "mass_budget.png")
    with open(pl.outdir("s1") / "mass_budget.md", "w") as f:
        f.write("| Component | Mass [g] | Status |\n|---|---:|---|\n")
        for k, v, s in rows:
            f.write(f"| {k} | {v * 1e3:.1f} | {s} |\n")
        f.write(f"| **Total** | **{total * 1e3:.1f}** | |\n| **Left under 750 g** | **{left * 1e3:.1f}** | |\n")
    summary["mass_total_g"], summary["mass_left_g"] = total * 1e3, left * 1e3

    # 3) hover throttle and current vs mass (two panels, one quantity each)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
    soc_end = 1.0 - P("battery.usable_fraction")
    for ci, (lab, soc) in enumerate((("full pack", 1.0), (f"{soc_end:.0%} charge left", soc_end))):
        hp = np.array([hover_point(m, 20, soc) for m in masses])
        axs[0].plot(masses * 1e3, hp[:, 0], color=pl.C[ci], label=lab)
        axs[1].plot(masses * 1e3, hp[:, 1], color=pl.C[ci], label=lab)
    axs[1].errorbar([P("mass.cap") * 1e3], [P("propulsion.hover_current_parts_list")], yerr=[[1.0], [1.0]],
                    fmt="o", color=pl.INK, ms=6, label="parts-list estimate (18-20 A)")
    axs[0].set(xlabel="All-up mass [g]", ylabel="Hover throttle u [-]", title="Hover throttle, 20 C")
    axs[1].set(xlabel="All-up mass [g]", ylabel="Hover current [A]", title="Hover current, 20 C")
    axs[0].legend(); axs[1].legend(fontsize=8)
    pl.save(fig, "s1", "hover_throttle_current.png")
    u750, I750, V750 = hover_point(P("mass.cap"), 20, 1.0)
    summary["hover_750g_full"] = {"u": u750, "I": I750, "V": V750}
    summary["hover_750g_end"] = dict(zip(("u", "I", "V"), hover_point(P("mass.cap"), 20, soc_end)))

    # 4) flight time vs mass
    fig, ax = plt.subplots(figsize=(7, 4.2))
    k_pl = parts_list_power_scale()
    for ci, tc in enumerate(TEMPS):
        ax.plot(masses * 1e3, [flight_time(m, tc) / 60 for m in masses], color=pl.C[ci], label=f"momentum-theory model, {tc} C")
    ax.plot(masses * 1e3, [flight_time(m, 20, power_scale=k_pl) / 60 for m in masses], color=pl.C[2], ls="--",
            label=f"scaled to parts-list 19 A hover (x{k_pl:.2f} power), 20 C")
    ft_pl = P("propulsion.flight_time_parts_list")
    ax.plot([P("mass.cap") * 1e3], [ft_pl], "o", color=pl.INK, label=f"parts-list estimate {ft_pl} min")
    ax.set(xlabel="All-up mass [g]", ylabel="Hover time to 80 % discharge [min]",
           title="Flight time vs mass (hover, with sag, R = 15 mOhm)")
    ax.legend(fontsize=8)
    pl.save(fig, "s1", "flight_time_vs_mass.png")
    summary["flight_time_750g_model_min"] = flight_time(P("mass.cap"), 20) / 60
    summary["flight_time_750g_partslist_min"] = flight_time(P("mass.cap"), 20, power_scale=k_pl) / 60
    summary["parts_list_power_scale"] = k_pl

    # 5) hop time histories for motor tau = 30/60/120 ms
    t_end = hop_duration()
    fig, axs = plt.subplots(3, 1, figsize=(8, 7.5), sharex=True)
    hop_stats = {}
    tau_lo, tau_hi = sweep("propulsion.motor_tau")
    for ci, tau in enumerate((tau_lo, P("propulsion.motor_tau"), tau_hi)):
        sol, out, t_td, v_td = Hop(motor_tau=tau).run(t_end)
        lab = f"motor tau = {tau * 1e3:.0f} ms"
        axs[0].plot(sol.t, sol.y[0], color=pl.C[ci], label=lab)
        axs[1].plot(sol.t, out["T"] / (P("mass.cap") * g), color=pl.C[ci], label=lab)
        axs[2].plot(sol.t, out["V"], color=pl.C[ci], label=lab)
        hop_stats[f"tau_{tau * 1e3:.0f}ms"] = {"overshoot_m": float(sol.y[0].max() - P("control.s1_hop_height")),
                                               "touchdown_speed": float(-v_td), "touchdown_time": float(t_td)}
    axs[0].plot(sol.t, out["z_ref"], color=pl.INK2, lw=1, ls=":", label="reference")
    axs[0].set(ylabel="Height z [m]", title="Hop to 1.0 m, hover, land (750 g, 20 C, full pack)")
    axs[1].set(ylabel="Thrust / weight [-]")
    axs[2].set(ylabel="Pack terminal voltage [V]", xlabel="Time [s]")
    axs[0].legend(fontsize=8)
    pl.save(fig, "s1", "hop_motor_lag.png")
    summary["hop"] = hop_stats

    # 6) ground effect ratio and landing with / without it
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    zr = np.linspace(0.27, 4.0, 400)
    raw = 1.0 / (1.0 - (1.0 / (4.0 * zr)) ** 2)
    used, _ = ground_effect_ratio(zr * P("propulsion.prop_radius"))
    axs[0].plot(zr, raw, color=pl.INK2, lw=1, ls="--", label="Cheeseman-Bennett formula")
    axs[0].plot(zr, used, color=pl.C[0], label=f"used in sim (held below z/R = {P('ground_effect.zr_clamp')})")
    axs[0].axvspan(0, P("ground_effect.zr_clamp"), color=pl.GRID, alpha=0.8)
    zr_landed = P("airframe.prop_height_landed") / P("propulsion.prop_radius")
    axs[0].axvline(zr_landed, color=pl.C[1], lw=1)
    axs[0].text(zr_landed + 0.05, 2.6, f"landed\nz/R = {zr_landed:.2f}", color=pl.C[1], fontsize=8)
    axs[0].set(xlim=(0, 4), ylim=(0.95, 3), xlabel="Prop height / prop radius z/R [-]",
               ylabel="Thrust ratio T_in-ground / T_free [-]", title="Ground effect")
    axs[0].legend(fontsize=8)
    t_land0 = P("control.s1_climb_time") + P("control.s1_hover_time") + P("control.s1_descent_time") - 1.0
    ge_stats = {}
    for ci, ge in enumerate((False, True)):
        h = Hop(ground_effect=ge)
        sol, out, t_td, v_td = h.run(t_end)
        m = sol.t > t_land0
        axs[1].plot(sol.t[m], sol.y[0][m], color=pl.C[ci], label=f"{'with' if ge else 'without'} ground effect; "
                    f"touchdown {-v_td:.2f} m/s at {t_td:.2f} s")
        ge_stats["with" if ge else "without"] = {"touchdown_speed": float(-v_td), "touchdown_time": float(t_td)}
        if ge:
            summary["min_zr_used"] = h.min_zr_used
    axs[1].set(xlabel="Time [s]", ylabel="Height z [m]", title="Landing with and without ground effect")
    axs[1].legend(fontsize=8)
    pl.save(fig, "s1", "ground_effect.png")
    summary["ground_effect_landing"] = ge_stats

    with open(pl.outdir("s1") / "summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=float)
    print("S1 summary")
    for k, v in summary.items():
        print(f"  {k}: {v}")
    return summary


if __name__ == "__main__":
    main()
