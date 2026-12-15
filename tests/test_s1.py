"""Sanity checks for S1 (sizing and 1-D vertical flight)."""
import numpy as np
import pytest

from sims import s1_sizing as s1
from sims.common.atmosphere import density, gravity
from sims.common.battery import Battery
from sims.common.params import P
from sims.common.thrust import ThrustMap, ground_effect_ratio

M = P("mass.cap")
G = gravity()


def hold(height):
    return lambda t: (height, 0.0, 0.0)


def test_hover_thrust_equals_weight():
    """Hovering far from the floor, thrust settles to the weight within 1 %."""
    W = M * G
    u0 = ThrustMap().throttle_for(W, Battery().v_full, density(20))
    sol, out, _, _ = s1.Hop(ref=hold(1.5)).run(10.0, z0=1.5, w0=float(u0), stop_at_touchdown=False)
    assert abs(out["T"][-1] / W - 1.0) < 0.01
    assert abs(sol.y[0][-1] - 1.5) < 0.005


def test_motors_off_is_free_fall():
    """No thrust, no drag: z(t) = z0 - g t^2 / 2 with the local g = 9.776 m/s^2."""
    t = np.linspace(0, 0.5, 51)
    sol, out, _, _ = s1.Hop(motors_off=True, drag=False, ref=hold(2.0)).run(
        0.5, z0=2.0, w0=0.0, stop_at_touchdown=False, t_eval=t)
    assert np.allclose(out["T"], 0.0)
    assert np.allclose(sol.y[0], 2.0 - 0.5 * G * t**2, atol=1e-6)
    accel = np.gradient(sol.y[1], t)
    assert np.allclose(accel, -9.776, atol=1e-3)


def test_halving_time_step_changes_hop_less_than_1pct():
    t_end = s1.hop_duration()
    t = np.linspace(0, 8.5, 851)
    a, *_ = s1.Hop().run(t_end, max_step=P("control.s1_max_step"), t_eval=t)
    b, *_ = s1.Hop().run(t_end, max_step=P("control.s1_max_step") / 2, t_eval=t)
    n = min(a.y.shape[1], b.y.shape[1])
    err = np.max(np.abs(a.y[0][:n] - b.y[0][:n])) / P("control.s1_hop_height")
    assert err < 0.01


def test_ground_effect_ratio_shape():
    R = P("propulsion.prop_radius")
    far, _ = ground_effect_ratio(100 * R)
    assert abs(far - 1.0) < 1e-3                                  # 1.0 far away
    z = np.linspace(0.5, 10, 200) * R
    r, _ = ground_effect_ratio(z)
    assert np.all(np.diff(r) < 0)                                 # rises as the floor gets closer
    assert r[0] > 1.3
    clamp = P("ground_effect.zr_clamp")
    below, zr_used = ground_effect_ratio(np.array([0.0, 0.1, 0.25, 0.4]) * R)
    assert np.all(zr_used >= clamp) and clamp >= 0.25            # never evaluated below z/R 0.25
    assert np.allclose(below, below[0]) and np.all(np.isfinite(below))


def test_ground_effect_never_used_below_quarter_radius_in_a_hop():
    h = s1.Hop()
    h.run(s1.hop_duration())
    assert h.min_zr_used >= 0.25
    assert h.min_zr_used >= P("ground_effect.zr_clamp")


def test_tw_limit_matches_hand_calculation():
    """Independent closed-form end-of-pack thrust (T ~ V^2, P ~ V^3) agrees with the solver."""
    tm, bat, rho = ThrustMap(), Battery(), density(24)
    a = bat.R * tm.P_max_ref * (rho / tm.rho_ref) / tm.V_ref**3      # I = a/R * V^2
    V = (-1 + np.sqrt(1 + 4 * a * bat.v_end)) / (2 * a)
    T = tm.T_max_ref * (V / tm.V_ref) ** 2 * rho / tm.rho_ref
    m_hand = T / (P("mass.tw_min") * G)
    assert abs(s1.tw_limit_mass(24) / m_hand - 1) < 1e-6
    assert 0.6 < m_hand < 1.3                                     # sane order of magnitude


@pytest.mark.xfail(strict=True, reason="Investigated: with maker thrust x 1.6 coax the 1.7 T/W limit is "
                   "~960-1000 g, not 750 g. 750 g corresponds to ~78 % of modelled thrust. See REPORT.md.")
def test_tw_limit_lands_near_750g():
    for tc in (20, 24):
        assert abs(s1.tw_limit_mass(tc) - M) / M < 0.05
