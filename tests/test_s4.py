"""Sanity checks for S4 (parts specifications and robustness)."""
import re

import numpy as np
import pytest

from sims import s1_sizing as s1
from sims import s2_planar as s2
from sims import s4_specs as s4
from sims.common.battery import Battery
from sims.common.params import P, ROOT, sweep

M = P("mass.cap")
K_NOM = P("propulsion.coax_thrust_factor")


def test_required_motor_thrust_gives_exactly_tw_1p7():
    """A motor that just meets the required maker-table thrust must give T/W = 1.7 at 750 g in the worst room."""
    for k in (K_NOM, P("s4.worst_coax")):
        need = s4.required_motor_thrust(k)
        derate = k / K_NOM * need / P("propulsion.single_motor_max_thrust")
        tw = s1.tw_at(M, 24, Battery().v_end, sweep("battery.r_internal")[1], derate=derate)[0]
        assert abs(tw - P("mass.tw_min")) / P("mass.tw_min") < 0.01, (k, tw)


def test_coax_go_no_go_lands_on_750g():
    k = s4.coax_min()
    assert abs(s1.tw_limit_mass(24, sweep("battery.r_internal")[1], derate=k / K_NOM) - M) < 1e-3


def test_gyroscopic_torque_is_zero_when_coax_rotors_spin_equally():
    rates = {"pid": dict(gimbal_rate=2.0, pitch_rate=1.0), "lqr": dict(gimbal_rate=5.0, pitch_rate=1.0)}
    b = s4.torque_budget(rates, split=0.0)
    assert b["terms"]["gyroscopic (rotor speed mismatch)"] == (0.0, 0.0)


def test_perfect_build_leaves_only_inertia_gyro_and_pad_load():
    """CoM on the motor axis and thrust line through the pivot: no in-flight load from either. The only CoM load
    left in the worst case is sitting on the pad with the gimbal at its stop: m_g g r_along sin(delta_max)."""
    rates = {"pid": dict(gimbal_rate=2.0, pitch_rate=1.0), "lqr": dict(gimbal_rate=5.0, pitch_rate=1.0)}
    b = s4.torque_budget(rates, r_lat=0.0, e=0.0)
    com = b["terms"]["CoM off the motor axis (or on the pad)"]
    pad = b["m_g"] * s4.gravity() * sweep("parts.gimbal_com_offset")[1] * np.sin(np.deg2rad(P("gimbal.limit")))
    assert com[0] == 0.0 and abs(com[1] - pad) < 1e-12
    assert b["terms"]["thrust line missing the pivot"] == (0.0, 0.0)


def test_zero_imperfections_reproduce_s2_exactly():
    """deadband = backlash = trim torque = gust = 0 must give the S2 result bit for bit."""
    f, s0 = s2.step_ref(2)
    a = s2.simulate("pid", 2, 3.0, f, s0=s0)
    b = s2.simulate("pid", 2, 3.0, f, s0=s0, deadband=0.0, gust_std=0.0,
                    plant_kw=dict(backlash=0.0, torque_bias=0.0))
    for k in ("x", "th", "dl"):
        assert np.array_equal(a[k], b[k])


def test_more_deadband_never_reduces_hover_wobble():
    db = np.deg2rad([0.0, 1.0, 2.0])
    xr, _, _ = s4.hover_runs("pid", 3, deadband=db)
    assert np.all(np.diff(xr) >= -1e-4), xr


def test_wire_resistance_matches_copper_resistivity():
    """R per metre = rho_cu / (pi d^2 / 4), with the AWG diameter d = 0.127 mm * 92^((36 - n) / 39)."""
    rho_cu = 1.72e-8
    for name, r in P("parts.wire_ohm_per_m").items():
        n = int(name[3:])
        d = 0.127e-3 * 92 ** ((36 - n) / 39)
        assert abs(r - rho_cu / (np.pi * d**2 / 4)) / r < 0.03, name


def test_every_spec_row_has_a_verdict():
    path = ROOT / "SPECS.md"
    if not path.exists():
        pytest.skip("SPECS.md not generated yet: run python -m sims.s4_specs")
    rows = [ln for ln in path.read_text().splitlines() if ln.startswith("| ") and not ln.startswith("| Part")]
    assert len(rows) >= 10
    for ln in rows:
        cells = [c.strip() for c in ln.strip("|").split("|")]
        assert len(cells) == 5, ln
        assert cells[3] in {"PASS", "MARGINAL", "FAIL", "MEASURE"}, ln
        assert not re.search(r"\bnan\b", ln), ln
