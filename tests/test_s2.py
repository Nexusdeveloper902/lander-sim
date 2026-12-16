"""Sanity checks for S2 (planar control through the gimbal)."""
import numpy as np
from scipy.linalg import expm

from sims import s2_planar as s2
from sims.common.atmosphere import gravity
from sims.common.params import P

M, G = P("mass.cap"), gravity()
DT = 1.0 / P("control.inner_rate")


def test_hover_forever_with_zero_gimbal_and_weight_thrust():
    plant = s2.Plant(1)
    s = np.zeros((1, s2.NX))
    s[0, s2.Z], s[0, s2.TC] = 1.0, M * G
    s0 = s.copy()
    for _ in range(int(60.0 / DT)):                      # one simulated minute
        s = plant.step(s, np.zeros(1), np.array([M * G]), DT)
    assert np.max(np.abs(s - s0)) < 1e-9


def test_fixed_gimbal_gives_theta_growth_T_l_sin_delta_over_I():
    d0 = np.deg2rad(2.0)
    plant = s2.Plant(1)
    s = np.zeros((1, s2.NX))
    s[0, s2.Z], s[0, s2.TC], s[0, s2.DL] = 1.0, M * G, d0
    t = 0.2
    for _ in range(int(round(t / DT))):
        s = plant.step(s, np.array([d0]), np.array([M * G]), DT)
    alpha = M * G * P("airframe.lever_arm") * np.sin(d0) / P("airframe.pitch_inertia")
    assert abs(s[0, s2.Q] / (alpha * t) - 1) < 1e-6        # q = alpha t
    assert abs(s[0, s2.TH] / (0.5 * alpha * t**2) - 1) < 1e-6   # theta = alpha t^2 / 2


def test_control_moment_matches_brief():
    T0 = M * G
    moment = T0 * P("airframe.lever_arm") * np.sin(np.deg2rad(P("gimbal.limit")))
    assert abs(moment - P("gimbal.moment_at_limit")) / P("gimbal.moment_at_limit") < 0.05


def run_linear_closed_loop(t_end, step):
    """Same LQR controller, but driving the linear hover model (exact zero-order-hold steps)."""
    A, B = s2.linear_model()
    A6, B6 = A[:6, :6], B[:6]
    big = np.zeros((8, 8))
    big[:6, :6], big[:6, 6:] = A6 * DT, B6 * DT
    E = expm(big)
    Ad, Bd = E[:6, :6], E[:6, 6:]
    ctl = s2.LQRController(1)
    T_lo, T_hi = s2.thrust_limits(np.array([M]))
    ref = np.array([[step, 1.0, 0, 0, 0, 0]])
    x = np.zeros(6)
    x[1] = 1.0
    xs = []
    for k in range(int(round(t_end / DT))):
        ctl.outer(np.array([[x[0], x[1], x[3], x[4]]]), ref, DT, np.array([True]))
        d, T = ctl.inner(np.array([[x[2], x[5]]]), DT, T_lo, T_hi, ref)
        x = Ad @ x + Bd @ np.array([d[0], T[0] - M * G])
        if k % 4 == 0:
            xs.append(x[0])
    return np.array(xs)


def test_linear_and_nonlinear_agree_for_10cm_step():
    step, t_end = 0.10, 6.0
    f, s0 = s2.step_ref(1, size=step)
    nl = s2.simulate("lqr", 1, t_end, f, s0=s0, latency=0.0, track_rate=P("control.inner_rate"), noise=False,
                     plant_kw={"ideal_actuators": True, "drag": False})
    lin = run_linear_closed_loop(t_end, step)
    err = np.max(np.abs(nl["x"][:, 0] - lin[: len(nl["x"])]))
    assert err / step < 0.03


def test_more_latency_never_helps_push_recovery():
    lat = np.arange(0.0, 0.201, 0.01)
    for c in ("pid", "lqr"):
        f, s0 = s2.step_ref(len(lat), size=0.0)
        o = s2.simulate(c, len(lat), 4.0, f, s0=s0, latency=lat, noise=False,
                        push=(P("s2_scenarios.push_force"), 0.5, P("s2_scenarios.push_time")))
        drift = np.abs(o["x"]).max(axis=0)
        assert np.all(np.diff(drift) >= -1e-6), f"{c}: drift fell as latency grew"


def test_more_latency_never_helps_step_overshoot_in_expected_range():
    lat = np.arange(0.0, 0.101, 0.01)
    for c in ("pid", "lqr"):
        m = s2.step_metrics(s2.run_step(c, n=len(lat), latency=lat, noise=False))
        drop = np.max(np.maximum.accumulate(m["overshoot"]) - m["overshoot"])
        assert drop < 0.01, f"{c}: overshoot improved by {drop:.2%} with more latency"


def test_nominal_design_passes():
    for c in ("pid", "lqr"):
        m = s2.step_metrics(s2.run_step(c))
        assert m["ok"][0]
        assert np.rad2deg(m["dmax"][0]) <= P("gimbal.limit") + 1e-9


def test_overshoot_stays_under_spec_for_every_step_size():
    """Both controllers must keep overshoot <= the 20 % spec for small and large steps, not only the 1 m step
    they were tuned on (the 2026-12-16 LQR retune fixed 21.6 % on a 0.25 m step)."""
    sizes = [0.25, 0.5, 1.0, 2.0]
    for c in ("pid", "lqr"):
        for size in sizes:
            f, s0 = s2.step_ref(1, size=size)
            out = s2.simulate(c, 1, P("s2_scenarios.step_duration"), f, s0=s0)
            m = s2.step_metrics(out, size=size)
            assert m["overshoot"][0] <= P("s2_scenarios.overshoot_max"), (c, size, m["overshoot"][0])
