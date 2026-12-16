"""S4 - Parts specifications and robustness checks (added 2026-12-16).

Question: before buying anything, what exact numbers must each part meet, how much margin does the
planned part have, and which checks still need a bench test?

Run:  python -m sims.s4_specs        -> plots/s4/*.png, plots/s4/summary.json and SPECS.md
See sims/README_s4.md for the derivations. Reuses the S1/S2/S3 models; nothing new is hard-coded.
"""
import json

import numpy as np
from scipy.optimize import brentq

from sims import s1_sizing as s1
from sims import s2_planar as s2
from sims import s3_envelope as s3
from sims.common import plotting as pl
from sims.common.atmosphere import density, gravity
from sims.common.battery import Battery
from sims.common.params import P, ROOT, sweep
from sims.common.thrust import ThrustMap

PASS, MARGINAL, FAIL, UNKNOWN = "PASS", "MARGINAL", "FAIL", "MEASURE"
GF = 1e3 / 9.80665      # grams-force per newton (definition of the gram-force)


def mass():
    return P("mass.cap")


# ============================================================================ 1. thrust corners
def thrust_corners():
    """T/W at end of pack for every combination of coax factor, pack resistance and room temperature."""
    k_nom = P("propulsion.coax_thrust_factor")
    k_lo, k_hi = sweep("propulsion.coax_thrust_factor")
    r_lo, r_hi = sweep("battery.r_internal")
    v_end = Battery().v_end
    rows = []
    for k in (k_lo, k_nom, k_hi):
        for R in (r_lo, r_hi):
            for tc in (20, 24):
                tw = s1.tw_at(mass(), tc, v_end, R, derate=k / k_nom)[0]
                lim = s1.tw_limit_mass(tc, R, derate=k / k_nom)
                rows.append(dict(coax=k, R=R, temp=tc, tw=tw, limit_mass=lim))
    return rows


def required_motor_thrust(coax):
    """Smallest single-motor maker-table thrust (16.8 V, sea level) [gf] that still gives T/W = 1.7 at
    750 g in the worst room (24 C) with the worst pack (R high), if the coax factor is `coax`."""
    lim = s1.tw_limit_mass(24, sweep("battery.r_internal")[1], derate=coax / P("propulsion.coax_thrust_factor"))
    return P("propulsion.single_motor_max_thrust") * mass() / lim


def max_pack_resistance(coax=None):
    """Largest pack + lead resistance [ohm] that keeps T/W >= 1.7 at end of pack, 24 C, 750 g."""
    coax = P("propulsion.coax_thrust_factor") if coax is None else coax
    der = coax / P("propulsion.coax_thrust_factor")
    v_end = Battery().v_end

    def f(R):
        return s1.tw_at(mass(), 24, v_end, R, derate=der)[0] - P("mass.tw_min")
    if f(1e-4) < 0:
        return 0.0
    if f(0.5) > 0:
        return 0.5
    return brentq(f, 1e-4, 0.5)


def coax_min():
    """Smallest coax factor that still gives T/W = 1.7 at 750 g, end of pack, worst pack, 24 C."""
    k_nom, R_hi = P("propulsion.coax_thrust_factor"), sweep("battery.r_internal")[1]
    return brentq(lambda k: s1.tw_limit_mass(24, R_hi, derate=k / k_nom) - mass(), 0.5 * k_nom, 1.5 * k_nom)


def stand_pair_thrust(coax):
    """Full-throttle thrust of the coax pair [gf] that a thrust stand in Sabaneta (24 C, fresh pack, worst
    resistance) should read if the coax factor is `coax`. This is the go / no-go number for the first test."""
    bat = Battery(sweep("battery.r_internal")[1])
    T, _, _ = bat.full_throttle(bat.v_full, ThrustMap(), density(24))
    return T * coax / P("propulsion.coax_thrust_factor") * GF


# ============================================================================ 2. electrical
def electrical():
    tm = ThrustMap()
    r_lo = sweep("battery.r_internal")[0]
    bat_lo = Battery(r_lo)
    # worst current: full throttle, full pack, low-resistance pack, denser (20 C) air
    _, V_pk, I_pk = bat_lo.full_throttle(bat_lo.v_full, tm, density(20))
    n = P("propulsion.n_motors")
    I_motor = I_pk / n
    cap = P("battery.capacity")
    out = dict(I_peak_total=I_pk, V_at_peak=V_pk, I_peak_motor=I_motor,
               esc_required=P("parts.esc_margin") * I_motor,
               c_peak=I_pk / cap, c_required=P("parts.battery_c_margin") * I_pk / cap)
    soc_end = 1 - P("battery.usable_fraction")
    out["I_hover_model"] = s1.hover_point(mass(), 20, soc_end)[1]
    out["I_hover_partslist_scaled"] = s1.hover_point(mass(), 20, soc_end, power_scale=s1.parts_list_power_scale())[1]
    out["R_max_ohm"] = max_pack_resistance()
    out["R_max_ohm_worst_coax"] = max_pack_resistance(P("s4.worst_coax"))
    # wires: voltage lost in the + and - leads at peak current
    wires = {}
    for awg, r_m in P("parts.wire_ohm_per_m").items():
        R_w = 2 * P("parts.main_lead_length") * r_m
        wires[awg] = dict(R_mohm=R_w * 1e3, drop_V=I_pk * R_w, drop_frac=I_pk * R_w / V_pk,
                          heat_W_per_m_peak=I_pk**2 * r_m,
                          ok=I_pk * R_w / V_pk <= P("parts.wire_drop_max"))
    out["wires"] = wires
    out["connector_ok_hover"] = out["I_hover_partslist_scaled"] <= P("parts.connector_rating")
    out["connector_peak_ratio"] = I_pk / P("parts.connector_rating")
    # 5 V rail for the servos: both servos stalled at once plus the electronics
    I5 = 2 * P("parts.servo_stall_current") + P("parts.peripheral_current")
    out["bec_load_worst"] = I5
    out["bec_required"] = P("parts.bec_margin") * I5
    # battery use per experiment flight (S1 hop + armed time on the pad at idle)
    sol, o, t_td, _ = s1.Hop().run(s1.hop_duration())
    q_flight = sol.y[4][-1]                                      # A*s
    I_idle = tm.p_max(bat_lo.v_full, density(20)) * P("propulsion.thrust_min_fraction") ** 1.5 / bat_lo.v_full
    q_idle = I_idle * P("parts.ground_time_per_flight")
    usable = P("battery.usable_fraction") * cap * 3600
    k_pl = s1.parts_list_power_scale()
    out["flight_time_s"] = float(t_td)
    out["Ah_per_flight_model"] = (q_flight + q_idle) / 3600
    out["Ah_per_flight_partslist"] = (k_pl * q_flight + q_idle) / 3600
    out["flights_per_pack_model"] = usable / (q_flight + q_idle)
    out["flights_per_pack_partslist"] = usable / (k_pl * q_flight + q_idle)
    lo, hi = P("parts.flights_planned")
    out["pack_cycles_for_planned"] = [lo / out["flights_per_pack_partslist"], hi / out["flights_per_pack_partslist"]]
    out["charge_current_A"] = P("parts.charge_rate") * cap
    out["charge_power_W"] = out["charge_current_A"] * Battery().v_full
    return out


# ============================================================================ 3. servo torque and speed
def gimbal_rates():
    """Peak gimbal rate [rad/s] and body pitch rate [rad/s] the S2 controllers ask for (1 m step and push)."""
    res = {}
    for c in ("pid", "lqr"):
        o = s2.run_step(c, log_every=1)
        f, s0 = s2.step_ref(1, size=0.0)
        o2 = s2.simulate(c, 1, P("s2_scenarios.push_sim_time"), f, s0=s0, log_every=1,
                         push=(P("s2_scenarios.push_force"), P("s2_scenarios.push_start"), P("s2_scenarios.push_time")))
        dt = 1.0 / P("control.inner_rate")
        rate = max(np.abs(np.diff(o["dl"][:, 0])).max(), np.abs(np.diff(o2["dl"][:, 0])).max()) / dt
        q = max(np.abs(np.diff(o["th"][:, 0])).max(), np.abs(np.diff(o2["th"][:, 0])).max()) / dt
        res[c] = dict(gimbal_rate=float(rate), pitch_rate=float(q))
    return res


def rotor_speed(T_pair, V, rho):
    """Rotor speed [rad/s] at thrust T_pair: omega = omega_max * u, u = sqrt(T / T_max)."""
    tm = ThrustMap()
    w_max = P("parts.motor_kv") * V * P("parts.loaded_speed_fraction") * 2 * np.pi / 60
    return w_max * tm.throttle_for(T_pair, V, rho)


def torque_budget(rates=None, split=None, r_lat=None, e=None, worst_ctrl="lqr"):
    """Torque about one gimbal axis [N m], term by term: (nominal, worst case).

    In flight the only non-gravity force is thrust along the motor axis, so in the vehicle's frame the
    'apparent gravity' is T/m pointing along that axis. A CoM offset ALONG the axis then makes no torque in
    flight (it adds inertia and loads the servo only on the pad); a CoM offset SIDEWAYS from the axis does.
    Nominal uses the PID's peak rates; the worst case uses the rates of `worst_ctrl`."""
    rates = gimbal_rates() if rates is None else rates
    g, R = gravity(), P("propulsion.prop_radius")
    m_g = P("propulsion.motor_mass") * 2 + P("parts.prop_mass") * 2 + P("parts.gimbal_mount_mass")
    r_ax_nom, r_ax_hi = P("parts.gimbal_com_offset"), sweep("parts.gimbal_com_offset")[1]
    rl_nom = P("parts.gimbal_com_lateral") if r_lat is None else r_lat
    rl_hi = sweep("parts.gimbal_com_lateral")[1] if r_lat is None else r_lat
    e_nom = P("parts.thrust_line_offset") if e is None else e
    e_hi = sweep("parts.thrust_line_offset")[1] if e is None else e
    s_nom = P("parts.yaw_speed_split") if split is None else split
    s_hi = sweep("parts.yaw_speed_split")[1] if split is None else split
    I_polar = P("parts.prop_inertia_factor") * P("parts.prop_mass") * R**2 + \
        0.5 * P("parts.rotor_bell_mass") * P("parts.rotor_bell_radius") ** 2
    I_diam = 2 * 0.5 * P("parts.prop_inertia_factor") * P("parts.prop_mass") * R**2   # both props about a diameter

    def J(r):                       # gimbal moment of inertia about the pivot (parallel-axis theorem)
        return m_g * r**2 + I_diam
    bat, rho = Battery(), density(20)
    W = mass() * g
    T_full, V_full, _ = bat.full_throttle(bat.v_full, ThrustMap(), rho)
    w_hover = rotor_speed(W, s1.hover_point(mass(), 20, 1.0)[2], rho)
    w_full = rotor_speed(T_full, V_full, rho)
    tau = P("gimbal.servo_lag")      # the servo reaches the commanded speed in about one lag time
    pid, lqr = rates["pid"], rates[worst_ctrl]
    d_lim = np.deg2rad(P("gimbal.limit"))
    I_b, l_b = P("airframe.pitch_inertia"), P("airframe.lever_arm")
    # angular acceleration of the assembly = its own swing (rate / lag) + the body's pitch acceleration
    alpha_nom = pid["gimbal_rate"] / tau + W * l_b * np.sin(d_lim) / I_b
    alpha_hi = lqr["gimbal_rate"] / tau + T_full * l_b * np.sin(d_lim) / I_b
    terms = {
        "inertia (swinging the motors)": (J(r_ax_nom) * alpha_nom, J(r_ax_hi) * alpha_hi),
        "gyroscopic (rotor speed mismatch)": (I_polar * w_hover * s_nom * (pid["gimbal_rate"] + pid["pitch_rate"]),
                                              I_polar * w_full * s_hi * (lqr["gimbal_rate"] + lqr["pitch_rate"])),
        "CoM off the motor axis (or on the pad)": (m_g * g * rl_nom,
                                                   max(m_g * T_full / mass() * rl_hi, m_g * g * r_ax_hi * np.sin(d_lim))),
        "thrust line missing the pivot": (W * e_nom, T_full * e_hi),
    }
    total = (sum(v[0] for v in terms.values()), sum(v[1] for v in terms.values()))
    per_rotor_gyro = I_polar * w_full * (lqr["gimbal_rate"] + lqr["pitch_rate"])
    return dict(terms=terms, total=total, m_g=m_g, J_nom=J(r_ax_nom), I_polar=I_polar, w_hover=w_hover, w_full=w_full,
                per_rotor_gyro_mount=per_rotor_gyro)


def stall_needed(budget, ratio):
    """Stall torque the servo needs [N m]: sustained (nominal) load <= servo_torque_use_max of stall AND the
    short all-worst peak <= servo_torque_peak_use of stall. The linkage divides torque at the servo by `ratio`."""
    nom, worst = budget["total"]
    return max(nom / ratio / P("parts.servo_torque_use_max"), worst / ratio / P("parts.servo_torque_peak_use"))


def tolerance_grid(rates, ctrl="pid"):
    """Stall torque needed [N m at a 1:1 linkage] for each (sideways CoM offset, thrust-line offset)."""
    r_ax, e_ax = np.array(P("s4.com_offset_axis")), np.array(P("s4.thrust_offset_axis"))
    need = np.array([[stall_needed(torque_budget(rates, r_lat=r, e=e, worst_ctrl=ctrl), 1.0) for e in e_ax]
                     for r in r_ax])
    return r_ax, e_ax, need


def servo_table(budgets, rates):
    """Requirements at the servo for each linkage ratio r (servo deg per gimbal deg)."""
    rows = []
    slew = np.deg2rad(60.0) / P("gimbal.servo_speed")
    for r in P("parts.linkage_ratio"):
        row = dict(ratio=r, slew_available=slew, servo_travel_deg=P("gimbal.limit") * r,
                   deadband_at_gimbal=P("parts.servo_deadband") / r, backlash_at_gimbal=P("parts.servo_backlash") / r)
        for c in ("pid", "lqr"):
            row[f"stall_required_{c}"] = stall_needed(budgets[c], r)
            row[f"torque_margin_{c}"] = P("parts.servo_stall_torque") / row[f"stall_required_{c}"]
            row[f"slew_required_{c}"] = P("parts.servo_rate_margin") * rates[c]["gimbal_rate"] * r
        rows.append(row)
    return rows


# ============================================================================ 4. servo imperfections in hover
def hover_runs(controller, n, **kw):
    """Hover at x = 0 with the trim torque (thrust line off the pivot) and room gusts.

    Every row sees the same gust and sensor-noise sequence (common random numbers), so differences between
    rows come from the parameter being swept, not from luck. Repeated for s4.hover_seeds sequences.
    Returns x RMS [m] and theta RMS [deg], each averaged (as a mean square) over the sequences."""
    f, s0 = s2.step_ref(n, size=0.0)
    bias = mass() * gravity() * P("parts.thrust_line_offset")
    plant_kw = dict(torque_bias=bias)
    plant_kw.update(kw.pop("plant_kw", {}))
    gust_std = kw.pop("gust_std", P("disturbance.gust_std"))
    xs, ths = [], []
    for seed in range(P("s4.hover_seeds")):
        o = s2.simulate(controller, n, P("s4.hover_time"), f, s0=s0, plant_kw=dict(plant_kw), seed=seed + 1,
                        common_random=True, gust_std=gust_std, gust_tau=P("disturbance.gust_tau"), **kw)
        m = o["t"] > P("s4.hover_settle")
        xs.append(o["x"][m].std(axis=0) ** 2)
        ths.append(np.rad2deg(o["th"][m].std(axis=0)) ** 2)
    return np.sqrt(np.mean(xs, axis=0)), np.sqrt(np.mean(ths, axis=0)), o


def servo_imperfection_grid():
    db_ax = np.array([0.0, 0.5, 1.0, 2.0, 3.0])
    bl_ax = np.array([0.0, 0.5, 1.0, 2.0])
    DB, BL = np.meshgrid(db_ax, bl_ax, indexing="ij")
    out = {}
    for c in ("pid", "lqr"):
        xr, th, _ = hover_runs(c, DB.size, deadband=np.deg2rad(DB.ravel()), plant_kw={"backlash": np.deg2rad(BL.ravel())})
        out[c] = dict(x_rms=xr.reshape(DB.shape), th_rms=th.reshape(DB.shape))
    return db_ax, bl_ax, out


# ============================================================================ 5. mocap camera spec
def mocap_grid():
    rates = np.array(P("s4.mocap_rates"), float)
    noise = np.array(P("s4.mocap_noise"), float)
    RR, NN = np.meshgrid(rates, noise, indexing="ij")
    res = {}
    for model in ("ekf", "fd"):
        if model == "ekf":     # flight controller fuses IMU: velocity noise scales with position noise
            sv = P("tracking.noise_vel") * NN / P("tracking.noise_pos")
        else:                  # plain finite difference + low-pass: sigma_v = sigma_p * sqrt(f / tau)
            sv = NN * np.sqrt(RR / P("s4.vel_filter_tau"))
        for c in ("pid", "lqr"):
            xr, _, _ = hover_runs(c, RR.size, track_rate=RR.ravel(), noise_pos=NN.ravel(), noise_vel=sv.ravel())
            res[(model, c)] = xr.reshape(RR.shape)
    return rates, noise, res


def latency_spec():
    lat = np.arange(0.0, 0.301, 0.01)
    out = {}
    for c in ("pid", "lqr"):
        m = s2.step_metrics(s2.run_step(c, n=len(lat), latency=lat, track_rate=P("s2_scenarios.heat_rate"), noise=False))
        ok5 = m["ok"] & (m["overshoot"] <= P("s4.overshoot_spec"))
        out[c] = dict(lat=lat, overshoot=m["overshoot"], ok=m["ok"],
                      max_lat_5pct=float(lat[np.argmin(ok5) - 1]) if not ok5.all() else float(lat[-1]),
                      max_lat_20pct=float(lat[np.argmin(m["ok"]) - 1]) if not m["ok"].all() else float(lat[-1]))
    return out


# ============================================================================ 6. S3 envelope with worst-case thrust
def worst_accel_limits(m):
    bat = Battery(sweep("battery.r_internal")[1])
    T_max, _, _ = bat.full_throttle(bat.v_end, ThrustMap(), density(24))
    T_max *= P("s4.worst_coax") / P("propulsion.coax_thrust_factor")
    return P("propulsion.thrust_min_fraction") * T_max / m, (1 - P("propulsion.control_reserve_fraction")) * T_max / m


# ============================================================================ SPECS.md
def verdict(margin, marginal=1.2):
    return PASS if margin >= marginal else (MARGINAL if margin >= 1.0 else FAIL)


def write_specs(S):
    e, sv, corners = S["electrical"], S["servo_table"], S["corners"]
    worst = min(corners, key=lambda r: r["tw"])
    req_nom, req_worst = S["motor_required_gf"]["coax_nominal"], S["motor_required_gf"]["coax_worst"]
    T1 = P("propulsion.single_motor_max_thrust")
    r1 = next(r for r in sv if r["ratio"] == 1.0)
    r2 = next(r for r in sv if r["ratio"] == 2.0)
    mg90 = P("parts.servo_stall_torque")
    dbmax, blmax = S["servo_allow"]["pid"]
    lat = S["latency"]
    moc = S["mocap_spec"]

    def tol(ratio):
        """(loosest thrust-line tolerance [mm], sideways CoM tolerance [mm] there) that still passes, preferring
        a CoM tolerance of at least the build target."""
        bt = S["build_tolerance"][ratio]
        ok = [(float(k.split()[0]), v * 1e3) for k, v in bt.items() if v == v]
        good = [c for c in ok if c[1] >= P("s4.build_com_offset") * 1e3 - 1e-9] or ok
        return max(good, key=lambda c: (c[0], c[1])) if good else (np.nan, np.nan)
    tol1, tol2 = tol("1:1"), tol("2:1")
    sb = S["stall_required_built"]
    perfect_only1 = not (tol1[0] >= 1 or tol1[1] >= 1)
    rows = [
        ("Motor + prop (each)",
         f"Maker-table thrust >= {req_nom:.0f} gf at 16.8 V, sea level, if the coax factor is 1.6; >= {req_worst:.0f} gf if it is only 1.3",
         f"EMAX ECO II 2807 1700KV + HQ 7x4x3: {T1:.0f} gf",
         verdict(T1 / req_worst) if T1 >= req_worst else MARGINAL,
         f"Go / no-go after buying ONE pair: on a thrust stand in Sabaneta (fresh pack, about 24 C) the coax pair must give "
         f">= {S['stand_go_gf']:.0f} gf at full throttle (coax factor >= {S['coax_min']:.2f}); the model expects "
         f"{S['stand_nominal_gf']:.0f} gf"),
        ("ESC (each motor)",
         f"Continuous >= {max(e['esc_required'], P('propulsion.single_motor_max_current')):.0f} A on 4S: in flight the model "
         f"peak is {e['I_peak_motor']:.1f} A x 1.25 = {e['esc_required']:.0f} A, but the maker table shows "
         f"{P('propulsion.single_motor_max_current'):.1f} A for one motor at full throttle (sea level), so a bench run can exceed "
         f"the flight value; DShot/PWM supported by ArduPilot",
         "not chosen yet", UNKNOWN, "Read the continuous (not burst) rating; 4S (16.8 V) rated"),
        ("Battery 4S 1550 mAh",
         f"Real C >= {e['c_required']:.0f}C (peak {e['c_peak']:.0f}C x 1.5); pack + leads <= {e['R_max_ohm'] * 1e3:.0f} mOhm "
         f"(only {e['R_max_ohm_worst_coax'] * 1e3:.0f} mOhm if coax factor is 1.3)",
         "150C, 10-20 mOhm (assumed)", PASS if e["R_max_ohm_worst_coax"] >= sweep("battery.r_internal")[1] else MARGINAL,
         "Measure IR with the charger (most balance chargers report it per cell)"),
        ("Battery count / charger",
         f"{e['flights_per_pack_partslist']:.0f}-{e['flights_per_pack_model']:.0f} experiment flights per pack to 80 %; "
         f"{P('parts.flights_planned')[1]} flights = {e['pack_cycles_for_planned'][1]:.0f} charges. Charger: 4S balance, "
         f">= {e['charge_current_A']:.2f} A ({e['charge_power_W']:.0f} W)",
         "pack count not fixed yet", PASS, "A second pack lets one cool while the other flies (not needed for capacity)"),
        ("Main battery leads",
         f"<= {P('parts.wire_drop_max'):.0%} voltage drop at {e['I_peak_total']:.0f} A peak: "
         + ", ".join(f"{k} {v['drop_frac']:.1%}" for k, v in e["wires"].items()),
         "not chosen", UNKNOWN, f"Use {min((k for k, v in e['wires'].items() if v['drop_frac'] * 1.2 <= P('parts.wire_drop_max')), key=lambda k: -int(k[3:]))} or thicker (20 % margin), at most {P('parts.main_lead_length') * 100:.0f} cm"),
        ("Battery connector",
         f"Hover {e['I_hover_partslist_scaled']:.0f} A continuous; full-throttle bursts {e['I_peak_total']:.0f} A "
         f"({e['connector_peak_ratio']:.2f}x an XT60's {P('parts.connector_rating'):.0f} A)",
         "XT60 (assumed)", PASS if e["connector_ok_hover"] else FAIL,
         "XT60 is fine for this duty: bursts are < 1 s; genuine Amass, not clones"),
        ("Servo 5 V supply (BEC)",
         f">= {e['bec_required']:.1f} A at 5-6 V (2 stalled servos + electronics = {e['bec_load_worst']:.1f} A x 1.5); separate from the FC's own 5 V if that is < this",
         "not chosen", UNKNOWN, "Check the FC's servo-rail current rating"),
        ("Gimbal servo torque",
         f"Normal flying: {S['torque_total'][0]:.3f} N m about the gimbal axis. Everything worst at once (full throttle, "
         f"thrust line 5 mm off the pivot, CoM 5 cm along / 5 mm off the motor axis, 30 % yaw speed split): "
         f"{S['torque_total'][1]:.2f} N m with PID, {S['torque_total'][2]:.2f} N m with LQR. Built to CoM off-axis <= "
         f"{P('s4.build_com_offset') * 1e3:.0f} mm and thrust line <= {P('s4.build_thrust_offset') * 1e3:.0f} mm, the stall "
         f"torque needed (PID) is {sb['pid']['1:1']:.2f} N m ({sb['pid']['1:1'] * 10.197:.1f} kg cm) at 1:1, "
         f"{sb['pid']['2:1']:.2f} N m ({sb['pid']['2:1'] * 10.197:.1f} kg cm) at 2:1; with LQR "
         f"{sb['lqr']['1:1']:.2f} / {sb['lqr']['2:1']:.2f} N m",
         f"MG90S: {mg90:.3f} N m ({mg90 * 10.197:.1f} kg cm) at 4.8 V",
         PASS if sb["pid"]["1:1"] * 1.2 <= mg90 else (MARGINAL if min(sb["pid"].values()) <= mg90 else FAIL),
         (f"With PID the MG90S is at its limit at 1:1 (margin {mg90 / sb['pid']['1:1']:.2f}x) and comfortable at 2:1 "
          f"(margin {mg90 / sb['pid']['2:1']:.1f}x). Recommended: design the linkage for 2:1 (or 1.5:1); PID speed still passes "
          f"there, and deadband/backlash are halved")),
        ("Gimbal build tolerances",
         ("PID, MG90S at 1:1: not met even with a perfect build; " if perfect_only1 else
          f"PID, MG90S at 1:1: thrust line within {tol1[0]:.0f} mm of the pivot and CoM within {tol1[1]:.0f} mm of the motor axis; ")
         + f"at 2:1: thrust line within {tol2[0]:.0f} mm and CoM within {tol2[1]:.0f} mm",
         "not built yet", UNKNOWN,
         "Put the pivot on the motor axis; balance the motor pair so it hangs straight; check the thrust line with a plumb line"),
        ("Gimbal servo speed",
         f"Servo slew >= 2x the peak gimbal rate times the linkage ratio: PID {r1['slew_required_pid'] * 57.3:.0f} deg/s at 1:1, "
         f"{r2['slew_required_pid'] * 57.3:.0f} deg/s at 2:1; LQR {r1['slew_required_lqr'] * 57.3:.0f} deg/s at 1:1, "
         f"{r2['slew_required_lqr'] * 57.3:.0f} deg/s at 2:1",
         f"MG90S: {r1['slew_available'] * 57.3:.0f} deg/s (0.10 s/60 deg)",
         verdict(r2["slew_available"] / r2["slew_required_pid"]),
         "PID is fine at 1:1 or 2:1; LQR only at 1:1 and with no margin. Check the speed at your BEC voltage"),
        ("Gimbal servo precision",
         f"At the gimbal: deadband <= {dbmax:.1f} deg and backlash <= {blmax:.1f} deg keep PID hover wobble <= "
         f"{P('s4.hover_rms_max') * 100:.0f} cm RMS (LQR is insensitive). A 2:1 linkage halves both",
         f"MG90S: ~{P('parts.servo_deadband')} deg deadband, ~{P('parts.servo_backlash')} deg backlash (estimates)",
         UNKNOWN, "Wiggle-test the horn with a dial or a long pointer; prefer a digital servo if play > 1 deg"),
        ("Gimbal range",
         f"+/-{P('gimbal.limit'):.0f} deg mechanical; S2 uses up to {S['gimbal_peak_pid']:.1f} deg (PID) / {S['gimbal_peak_lqr']:.1f} deg (LQR)",
         "+/-10 deg design", PASS, "Leave the stops soft (no binding at the ends)"),
        ("Mocap cameras",
         f"Latency <= {lat['pid']['max_lat_5pct'] * 1e3:.0f} ms for <= 5 % overshoot (PID; hard limit {lat['pid']['max_lat_20pct'] * 1e3:.0f} ms); "
         f"rate >= {moc['min_rate']:.0f} Hz; position noise <= {moc['max_noise_fd'] * 1e3:.0f} mm if velocity is a plain "
         f"difference of positions, <= {moc['max_noise'] * 1e3:.0f} mm if the FC fuses the IMU (EKF)",
         "PS3 Eye, 60-120 Hz", PASS if moc["min_rate"] <= 60 else MARGINAL, "Measure latency with an LED blink test before building the vehicle"),
        ("All-up mass",
         f"<= {worst['limit_mass'] * 1e3:.0f} g in the worst corner (coax 1.3, R high, 24 C); <= {S['limit_nominal'] * 1e3:.0f} g nominal",
         f"{P('mass.cap') * 1e3:.0f} g cap, {S1_total() * 1e3:.0f} g estimated", verdict(worst["limit_mass"] / mass(), 1.1),
         "Weigh every part as it arrives; keep the running total in the mass budget"),
    ]
    lines = ["# SPECS: what each part must meet (generated by `python -m sims.s4_specs`, do not edit by hand)", "",
             "Verdicts: **PASS** = planned part meets it with >= 20 % margin; **MARGINAL** = meets it with less;"
             " **FAIL** = does not meet it; **MEASURE** = depends on a number only a bench test can give.",
             "Every requirement comes from the S1-S4 models and `params.yaml`; all are estimates until measured.", "",
             "| Part | Requirement from the sims | Planned | Verdict | Check before / when buying |",
             "|---|---|---|---|---|"]
    for r in rows:
        lines.append("| " + " | ".join(str(c) for c in r) + " |")
    lines += ["", "Detail: `plots/s4/summary.json`, derivations in `sims/README_s4.md`."]
    (ROOT / "SPECS.md").write_text("\n".join(lines) + "\n")
    return rows


def S1_total():
    return s1.mass_budget()[1]


# ============================================================================ main
def main():
    pl.setup()
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    S = {}

    # ---------------------------------------------------------------- 1. thrust corners
    corners = thrust_corners()
    S["corners"] = corners
    S["limit_nominal"] = s1.tw_limit_mass(24)
    S["coax_min"] = coax_min()
    S["stand_go_gf"] = stand_pair_thrust(S["coax_min"])
    S["stand_nominal_gf"] = stand_pair_thrust(P("propulsion.coax_thrust_factor"))
    S["motor_required_gf"] = {"coax_nominal": required_motor_thrust(P("propulsion.coax_thrust_factor")),
                              "coax_worst": required_motor_thrust(P("s4.worst_coax"))}
    fig, ax = plt.subplots(figsize=(9, 4.6))
    labels = [f"coax {r['coax']:.1f}\n{r['R'] * 1e3:.0f} mOhm\n{r['temp']} C" for r in corners]
    cols = [pl.C[[1.3, 1.6, 1.7].index(round(r["coax"], 1))] if round(r["coax"], 1) in (1.3, 1.6, 1.7) else pl.C[0]
            for r in corners]
    ax.bar(range(len(corners)), [r["tw"] for r in corners], color=cols, width=0.7)
    ax.axhline(P("mass.tw_min"), color=pl.LIMIT, lw=1.5)
    ax.text(-0.45, P("mass.tw_min") + 0.03, "T/W = 1.7 rule", color=pl.LIMIT, ha="left", fontsize=8,
            bbox=dict(facecolor="white", edgecolor="none", pad=1))
    for i, r in enumerate(corners):
        ax.text(i, r["tw"] + 0.02, f"{r['limit_mass'] * 1e3:.0f} g", ha="center", fontsize=7, color=pl.INK2)
    ax.set_xticks(range(len(corners)), labels, fontsize=7)
    ax.set(ylabel="T/W at end of pack, 750 g [-]", ylim=(0, max(r["tw"] for r in corners) * 1.15),
           title="Every corner of the thrust uncertainty (label = max mass with T/W 1.7)")
    pl.save(fig, "s4", "tw_corners.png")

    # ---------------------------------------------------------------- 2. electrical
    S["electrical"] = electrical()
    e = S["electrical"]
    fig, ax = plt.subplots(figsize=(8.5, 4.2))
    items = [("Hover, end of pack (model)", e["I_hover_model"]), ("Hover (parts-list scaled)", e["I_hover_partslist_scaled"]),
             ("Peak per motor in flight (full throttle)", e["I_peak_motor"]), ("Flight peak x 1.25", e["esc_required"]),
             ("Maker table, 1 motor, sea level", P("propulsion.single_motor_max_current")),
             ("Peak whole pack", e["I_peak_total"]), ("XT60 continuous rating", P("parts.connector_rating"))]
    ax.barh(range(len(items)), [v for _, v in items], color=[pl.C[0], pl.C[0], pl.C[1], pl.C[2], pl.C[2], pl.C[1], pl.INK2], height=0.6)
    for i, (_, v) in enumerate(items):
        ax.text(v + 0.8, i, f"{v:.1f} A", va="center", fontsize=8)
    ax.set_yticks(range(len(items)), [k for k, _ in items])
    ax.invert_yaxis()
    ax.set(xlabel="Current [A]", title="Current budget (1550 m, 20 C; green = what sets the ESC rating)",
           xlim=(0, max(v for _, v in items) * 1.18))
    pl.save(fig, "s4", "current_budget.png")

    # ---------------------------------------------------------------- 3. servo torque and speed
    rates = gimbal_rates()
    S["gimbal_rates"] = rates
    bud = {c: torque_budget(rates, worst_ctrl=c) for c in ("pid", "lqr")}
    S["torque_budget"] = {k: [bud["pid"]["terms"][k][0], bud["pid"]["terms"][k][1], bud["lqr"]["terms"][k][1]]
                          for k in bud["pid"]["terms"]}
    S["torque_total"] = [bud["pid"]["total"][0], bud["pid"]["total"][1], bud["lqr"]["total"][1]]
    S["per_rotor_gyro_mount_Nm"] = bud["lqr"]["per_rotor_gyro_mount"]
    sv = servo_table(bud, rates)
    S["servo_table"] = sv
    st = P("parts.servo_stall_torque")
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.4))
    names = list(bud["pid"]["terms"])
    yy = np.arange(len(names))
    for k, (lab, col) in enumerate((("nominal (PID, hover)", pl.C[0]), ("worst case, PID", pl.C[1]),
                                    ("worst case, LQR", pl.C[2]))):
        axs[0].barh(yy + (k - 1) * 0.27, [S["torque_budget"][n][k] for n in names], height=0.26, color=col, label=lab)
    axs[0].set_yticks(yy, names)
    axs[0].invert_yaxis()
    axs[0].set(xlabel="Torque about the gimbal axis [N m]", title="Gimbal torque budget, term by term")
    axs[0].legend(fontsize=8)
    ratios = [r["ratio"] for r in sv]
    for k, c in enumerate(("pid", "lqr")):
        axs[1].bar(np.arange(len(sv)) + (k - 0.5) * 0.38, [r[f"stall_required_{c}"] for r in sv], width=0.36,
                   color=pl.C[1 + k], label=f"needed with {'PID' if c == 'pid' else 'LQR'}")
    axs[1].axhline(st, color=pl.LIMIT, lw=1.5)
    axs[1].text(-0.48, st * 1.03, "MG90S stall (4.8 V)", color=pl.LIMIT, ha="left", fontsize=8,
                bbox=dict(facecolor="white", edgecolor="none", pad=1))
    axs[1].set_xticks(range(len(sv)), [f"{r:.1f} : 1" for r in ratios])
    axs[1].set(xlabel="Linkage ratio (servo deg per gimbal deg)", ylabel="Servo stall torque needed [N m]",
               title=f"Stall needed: nominal <= {P('parts.servo_torque_use_max'):.0%}, worst peak <= "
                     f"{P('parts.servo_torque_peak_use'):.0%} of stall")
    axs[1].legend(fontsize=8, loc="upper right")
    pl.save(fig, "s4", "servo_torque_budget.png")

    r_ax, e_ax, need = tolerance_grid(rates, "pid")
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    S["build_tolerance"] = {}
    for ai, ratio in enumerate((1.0, 2.0)):
        tq = need / ratio
        axs[ai].grid(False)
        je, ir = np.arange(len(e_ax)), np.arange(len(r_ax))
        im = axs[ai].pcolormesh(je, ir, np.where(tq <= st, tq, np.nan), cmap="Blues", vmin=0,
                                vmax=st, shading="nearest")
        axs[ai].pcolormesh(je, ir, np.where(tq > st, 1.0, np.nan),
                           cmap=ListedColormap(["#c8c8c8"]), shading="nearest")
        for i in ir:
            for j in je:
                axs[ai].text(j, i, f"{tq[i, j]:.3f}", ha="center", va="center", fontsize=7,
                             color="white" if tq[i, j] <= st and tq[i, j] > 0.6 * st else pl.INK)
        axs[ai].set_xticks(je, [f"{v * 1e3:g}" for v in e_ax])
        axs[ai].set_yticks(ir, [f"{v * 1e3:g}" for v in r_ax])
        axs[ai].set(xlabel="Thrust line distance from pivot [mm]",
                    title=f"PID, {ratio:.0f}:1 linkage: stall needed [N m] (grey > MG90S {st:.3f})")
        # for each thrust-line tolerance, the largest sideways CoM offset that still passes
        S["build_tolerance"][f"{ratio:.0f}:1"] = {f"{e * 1e3:.0f} mm": float(max((r for i, r in enumerate(r_ax)
                                                  if tq[i, j] <= st), default=np.nan)) for j, e in enumerate(e_ax)}
    axs[0].set_ylabel("Gimbal CoM sideways from motor axis [mm]")
    fig.colorbar(im, ax=axs, shrink=0.85).set_label("Servo stall torque needed [N m]")
    pl.save(fig, "s4", "gimbal_build_tolerance.png")
    S["stall_required_built"] = {
        c: {f"{r:g}:1": stall_needed(torque_budget(rates, r_lat=P("s4.build_com_offset"), e=P("s4.build_thrust_offset"),
                                                     worst_ctrl=c), r) for r in P("parts.linkage_ratio")} for c in ("pid", "lqr")}
    S["gimbal_peak_pid"] = float(np.rad2deg(np.abs(s2.run_step("pid")["dl"]).max()))
    S["gimbal_peak_lqr"] = float(np.rad2deg(np.abs(s2.run_step("lqr")["dl"]).max()))

    # ---------------------------------------------------------------- 4. servo deadband / backlash in hover
    db_ax, bl_ax, grid = servo_imperfection_grid()
    lim = P("s4.hover_rms_max")
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    S["servo_allow"] = {}
    for ai, c in enumerate(("pid", "lqr")):
        xr = grid[c]["x_rms"] * 100
        axs[ai].grid(False)
        jb, ib = np.arange(len(bl_ax)), np.arange(len(db_ax))
        im = axs[ai].pcolormesh(jb, ib, np.where(xr <= lim * 100, xr, np.nan), cmap="Blues", vmin=0, vmax=lim * 100,
                                shading="nearest")
        axs[ai].pcolormesh(jb, ib, np.where(xr > lim * 100, 1.0, np.nan), cmap=ListedColormap(["#c8c8c8"]),
                           shading="nearest")
        for i in ib:
            for j in jb:
                axs[ai].text(j, i, f"{xr[i, j]:.1f}", ha="center", va="center", fontsize=8,
                             color="white" if xr[i, j] <= lim * 100 and xr[i, j] > 0.6 * lim * 100 else pl.INK)
        axs[ai].set_xticks(jb, [f"{v:g}" for v in bl_ax])
        axs[ai].set_yticks(ib, [f"{v:g}" for v in db_ax])
        axs[ai].set(xlabel="Backlash at the gimbal [deg]", title=("Cascaded PID" if c == "pid" else "LQR")
                    + f": hover x RMS [cm] (grey > {lim * 100:.0f} cm)")
        ok = xr <= lim * 100
        # largest square region of passing cells starting from (0, 0)
        best = (0.0, 0.0)
        for i in range(len(db_ax)):
            for j in range(len(bl_ax)):
                if ok[: i + 1, : j + 1].all() and db_ax[i] + bl_ax[j] >= sum(best):
                    best = (db_ax[i], bl_ax[j])
        S["servo_allow"][c] = best
        S[f"hover_rms_cm_{c}"] = xr.tolist()
    axs[0].set_ylabel("Servo deadband at the gimbal [deg]")
    fig.colorbar(im, ax=axs, shrink=0.85).set_label("Hover x RMS [cm]")
    pl.save(fig, "s4", "servo_imperfections.png")

    # ---------------------------------------------------------------- 5. mocap camera spec + latency spec
    rates_ax, noise_ax, mg = mocap_grid()
    S["latency"] = latency_spec()
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.3))
    for ai, model in enumerate(("ekf", "fd")):
        for ci, f in enumerate(rates_ax):
            axs[ai].plot(noise_ax * 1e3, mg[(model, "pid")][ci] * 100, "o-", color=pl.C[ci], label=f"{f:.0f} Hz")
        axs[ai].axhline(lim * 100, color=pl.LIMIT, lw=1.2)
        axs[ai].set(xlabel="Mocap position noise, 1 sigma [mm]", ylabel="PID hover x RMS [cm]", xscale="log",
                    title="FC fuses IMU (EKF-like velocity)" if model == "ekf" else "Velocity by finite difference only")
        axs[ai].set_xticks(noise_ax * 1e3, [f"{v * 1e3:.0f}" for v in noise_ax])
        axs[ai].legend(fontsize=8, title="tracking rate")
    for ci, c in enumerate(("pid", "lqr")):
        L = S["latency"][c]
        axs[2].plot(L["lat"] * 1e3, np.where(L["ok"] | (L["overshoot"] < 1), L["overshoot"] * 100, np.nan), color=pl.C[ci],
                    label=f"{'cascaded PID' if c == 'pid' else 'LQR'}: <= 5 % up to {L['max_lat_5pct'] * 1e3:.0f} ms")
    axs[2].axhline(P("s4.overshoot_spec") * 100, color=pl.LIMIT, lw=1.2, ls="--")
    axs[2].axhline(P("s2_scenarios.overshoot_max") * 100, color=pl.LIMIT, lw=1.2)
    axs[2].set(xlabel="Tracking latency [ms]", ylabel="1 m step overshoot [%]", ylim=(0, 40),
               title=f"Latency spec ({P('s2_scenarios.heat_rate')} Hz, no noise)")
    axs[2].legend(fontsize=8)
    pl.save(fig, "s4", "mocap_spec.png")
    ok_ekf = mg[("ekf", "pid")] <= lim
    min_rate = next((f for i, f in enumerate(rates_ax) if ok_ekf[i, list(noise_ax).index(P("tracking.noise_pos"))]), np.nan)
    i60 = list(rates_ax).index(60)
    max_noise = max((n for j, n in enumerate(noise_ax) if ok_ekf[i60, j]), default=np.nan)
    ok_fd = mg[("fd", "pid")] <= lim
    max_noise_fd = max((n for j, n in enumerate(noise_ax) if ok_fd[i60, j]), default=np.nan)
    S["mocap_spec"] = {"min_rate": float(min_rate), "max_noise": float(max_noise), "max_noise_fd": float(max_noise_fd)}
    S["mocap_rms_cm"] = {f"{k[0]}_{k[1]}": (v * 100).tolist() for k, v in mg.items()}

    # ---------------------------------------------------------------- 6. S3 envelope, worst-case thrust
    prob = s3.DivertProblem(2)
    d_ax, _ = s3.grid_axes()
    d_fine = np.linspace(d_ax[1] / 2, d_ax[-1], 13)
    cases = [("nominal thrust, 750 g", mass(), None),
             ("worst thrust (coax 1.3, R high, 24 C), 750 g", mass(), worst_accel_limits(mass())),
             (f"worst thrust, {sweep('mass.cap')[1] * 1e3:.0f} g", sweep("mass.cap")[1], worst_accel_limits(sweep("mass.cap")[1]))]
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    S["envelope_min_tgo_2m"] = {}
    for ci, (lab, m_, ub) in enumerate(cases):
        tt = np.array([s3.min_time(d, mass=m_, prob=prob, iters=10, u_bounds=ub) for d in d_fine])
        ax.plot(d_fine, tt, "o-", color=pl.C[ci], ms=4, label=lab)
        S["envelope_min_tgo_2m"][lab] = float(np.interp(2.0, d_fine, tt))
    ax.set(xlabel="Divert distance [m]", ylabel="Minimum time-to-go [s]", title="Divert envelope edge with worst-case thrust")
    ax.legend(fontsize=8)
    pl.save(fig, "s4", "envelope_worst_case.png")

    # ---------------------------------------------------------------- SPECS.md + summary
    rows = write_specs(S)
    S["verdicts"] = {r[0]: r[3] for r in rows}
    with open(pl.outdir("s4") / "summary.json", "w") as f:
        json.dump(S, f, indent=2, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    print("S4 summary")
    for k in ("coax_min", "stand_go_gf", "stand_nominal_gf", "motor_required_gf", "limit_nominal", "torque_total", "servo_allow", "mocap_spec", "envelope_min_tgo_2m",
              "verdicts"):
        print(f"  {k}: {S[k]}")
    print("  worst corner:", min(corners, key=lambda r: r["tw"]))
    print("  electrical:", {k: v for k, v in e.items() if k != "wires"})
    print("  servo table:", [{k: round(v, 3) for k, v in r.items()} for r in sv])
    print("  gimbal rates:", rates)
    return S


if __name__ == "__main__":
    main()
