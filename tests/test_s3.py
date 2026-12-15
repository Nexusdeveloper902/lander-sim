"""Sanity checks for S3 (divert envelope)."""
import numpy as np
import pytest

from sims import s3_envelope as s3
from sims.common.atmosphere import gravity
from sims.common.params import P

G = gravity()


@pytest.fixture(scope="module")
def prob():
    return s3.DivertProblem(2)


@pytest.fixture(scope="module")
def coarse(prob):
    d_ax = np.linspace(0.0, 2.5, 11)
    t_ax = np.linspace(0.5, 4.0, 8)
    return s3.reach_map(d_ax=d_ax, t_ax=t_ax, prob=prob)


def test_zero_divert_always_reachable(prob):
    _, t_ax = s3.grid_axes()
    for tg in t_ax:
        r0, v0 = s3.nominal_state(tg)
        res = prob.solve(r0, v0, r0 * np.array([1, 0]), tg)
        assert s3.classify(res)[0] == s3.REACHABLE, f"0 m divert unreachable at t_go = {tg}"


def test_no_cell_is_dropped(coarse):
    st = coarse["status"]
    assert st.shape == (8, 11)
    assert all(s in (s3.REACHABLE, s3.INFEASIBLE, s3.CHECK_FAILED, s3.SOLVER_ERROR) for s in st.ravel())
    assert (st == s3.INFEASIBLE).any()                     # the hard corner really is marked unreachable
    assert st[0, -1] != s3.REACHABLE                         # 2.5 m in 0.5 s is impossible


def test_reachability_never_improves_with_more_distance_or_less_time(coarse):
    R = coarse["status"] == s3.REACHABLE
    # more distance (to the right) never turns unreachable into reachable
    assert not np.any(~R[:, :-1] & R[:, 1:])
    # less time (row above = more time) never turns unreachable into reachable
    assert not np.any(~R[1:, :] & R[:-1, :])


@pytest.mark.parametrize("tilt", [20.0, 30.0, 45.0])
def test_wide_cone_high_thrust_matches_bang_bang_time(tilt):
    """Level rest-to-rest move with thrust bounds far away: min time -> 2 sqrt(d / (g tan tilt))."""
    level = s3.DivertProblem(2, level=True)
    r0, v0 = np.array([-1.0, 1.0]), np.zeros(2)
    for d in (0.5, 1.0, 2.0):
        t = s3.min_time(d, prob=level, start=(r0, v0), tilt_deg=tilt, u_bounds=(0.5, 50 * G), hi=6.0, iters=18)
        t_bb = 2 * np.sqrt(d / (G * np.tan(np.deg2rad(tilt))))
        assert abs(t / t_bb - 1) < 0.01


def test_every_solved_path_is_checked_and_checks_catch_violations(prob):
    r0, v0 = s3.nominal_state(2.0)
    res = prob.solve(r0, v0, np.array([P("s3.pad_a_x") + 1.0, 0.0]), 2.0)
    st, chk = s3.classify(res)
    assert st == s3.REACHABLE and chk["ok"]
    for key in ("thrust_max", "thrust_min", "cone", "floor", "dynamics", "land_pos", "land_vel", "lossless"):
        assert key in chk
    # tamper: a path that dips below the floor, tilts past the cone, and exceeds max thrust must fail
    bad = dict(res, r=res["r"].copy(), u=res["u"].copy())
    bad["r"][5, -1] = -0.2
    assert not s3.check_path(bad)["floor"]
    bad2 = dict(res, tilt=1.0)
    assert not s3.check_path(bad2)["cone"]
    bad3 = dict(res, u_hi=res["u_hi"] * 0.3)
    assert not s3.check_path(bad3)["thrust_max"]


def test_3d_agrees_with_2d_for_in_plane_diverts(prob):
    p3 = s3.DivertProblem(3)
    for tg, d in ((0.75, 0.5), (1.0, 1.0), (2.0, 2.5), (1.2, 2.0), (3.0, 1.5)):
        a2, b2 = s3.nominal_state(tg, 2)
        a3, b3 = s3.nominal_state(tg, 3)
        s2d = s3.classify(prob.solve(a2, b2, np.array([a2[0] + d, 0.0]), tg))[0]
        s3d = s3.classify(p3.solve(a3, b3, np.array([a3[0] + d, 0.0, 0.0]), tg))[0]
        assert s2d == s3d


def test_keepout_paths_avoid_pillar_on_both_sides():
    p3 = s3.DivertProblem(3, keepout=True)
    c, rad = s3.keepout_geometry()
    tg = P("s3.keepout_example_tgo")
    r0, v0 = s3.nominal_state(tg, 3)
    xa, xb = P("s3.keepout_example_x")
    r0[0] = xa
    for side in (1, -1):
        res = s3.solve_with_keepout(p3, r0, v0, np.array([xb, 0.0, 0.0]), tg, side)
        st, chk = s3.classify(res, keepout=(c, rad))
        assert st == s3.REACHABLE and chk["keepout"]
        y_mid = res["r"][len(res["r"]) // 2, 1]
        assert np.sign(y_mid - c[1]) == side
