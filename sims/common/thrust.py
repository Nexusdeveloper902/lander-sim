"""Thrust map, electrical power and ground effect for the coaxial pair.

Symbols (match the README):
    T_max(V, rho) = k_coax * T1_ref * (V / V_ref)^n * (rho / rho_ref)        max thrust [N]
    T(u, V, rho)  = u^2 * T_max(V, rho)                                       u = normalised throttle 0..1
    P(T, rho)     = P_max_ref * (T / T_max_ref)^1.5 * sqrt(rho_ref / rho)     electrical power [W]
    I             = P / V                                                     battery current [A]

T ~ u^2 is a stand-in: thrust grows with rotor speed squared and rotor speed is
roughly proportional to throttle. Power ~ T^1.5 comes from momentum theory
(ideal induced power = T^1.5 / sqrt(2 rho A)); scaling it from the maker's
full-throttle point keeps the real motor/prop/ESC losses in it.
"""
import numpy as np

from .atmosphere import gravity
from .params import P, gf_to_newton


class ThrustMap:
    def __init__(self, coax_thrust_factor=None):
        self.k_coax = P("propulsion.coax_thrust_factor") if coax_thrust_factor is None else coax_thrust_factor
        self.T1_ref = gf_to_newton(P("propulsion.single_motor_max_thrust"))      # one motor, N
        self.I1_ref = P("propulsion.single_motor_max_current")                   # one motor, A
        self.V_ref = P("propulsion.reference_voltage")
        self.rho_ref = P("environment.rho_sea_level")
        self.n = P("propulsion.thrust_voltage_exponent")
        self.k_pow = P("propulsion.coax_power_factor")
        # reference full-throttle point of the whole coax pair
        self.T_max_ref = self.k_coax * self.T1_ref                               # N
        self.P_max_ref = self.k_pow * self.I1_ref * self.V_ref                   # W
        self.u_min = np.sqrt(P("propulsion.thrust_min_fraction"))

    # ---- thrust -------------------------------------------------------
    def t_max(self, V, rho):
        """Max thrust of the pair at battery terminal voltage V and air density rho [N]."""
        return self.T_max_ref * (V / self.V_ref) ** self.n * (rho / self.rho_ref)

    def thrust(self, u, V, rho):
        """Thrust at normalised throttle u (0..1)."""
        return u ** 2 * self.t_max(V, rho)

    def throttle_for(self, T, V, rho):
        """Inverse map: throttle u that gives thrust T (clipped to 0..1)."""
        return np.sqrt(np.clip(T / self.t_max(V, rho), 0.0, 1.0))

    # ---- power / current -----------------------------------------------
    def p_max(self, V, rho):
        """Electrical power at full throttle [W]; P ~ rho * omega^3 and omega ~ V."""
        return self.P_max_ref * (V / self.V_ref) ** (1.5 * self.n) * (rho / self.rho_ref)

    def power(self, T, V, rho):
        """Electrical power to make thrust T [W]. With n = 2 the V dependence cancels."""
        return self.p_max(V, rho) * (T / self.t_max(V, rho)) ** 1.5

    def current(self, T, V, rho):
        return self.power(T, V, rho) / V


def ground_effect_ratio(z_prop, R=None, zr_clamp=None):
    """Cheeseman-Bennett ground effect T_in / T_out = 1 / (1 - (R / 4z)^2).

    z_prop is the height of the prop disc above the floor. The formula blows up
    at z/R = 0.25, so it is never evaluated below z/R = zr_clamp (>= 0.25);
    closer than that the ratio is held at its clamp value.
    Returns (ratio, z_over_R_actually_used).
    """
    R = P("propulsion.prop_radius") if R is None else R
    zr_clamp = P("ground_effect.zr_clamp") if zr_clamp is None else zr_clamp
    assert zr_clamp >= P("ground_effect.zr_formula_valid_min")
    zr = np.maximum(np.asarray(z_prop, dtype=float) / R, zr_clamp)
    ratio = 1.0 / (1.0 - (1.0 / (4.0 * zr)) ** 2)
    return ratio, zr


def weight(mass):
    return mass * gravity()
