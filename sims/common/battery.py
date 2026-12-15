"""4S LiPo: open-circuit voltage vs state of charge, minus I*R sag.

    V_term = OCV(SoC) - I * R
Because the motors draw a power (not a current), I = P / V_term and the
terminal voltage solves  V^2 - OCV*V + P*R = 0  ->  V = (OCV + sqrt(OCV^2 - 4PR)) / 2.
"""
import numpy as np
from scipy.optimize import brentq

from .params import P


class Battery:
    def __init__(self, r_internal=None):
        self.cells = P("battery.cells")
        self.capacity_As = P("battery.capacity") * 3600.0          # amp-seconds (coulombs)
        self.R = P("battery.r_internal") if r_internal is None else r_internal
        self.soc_tab = np.array(P("battery.ocv_soc"))
        self.ocv_tab = np.array(P("battery.ocv_cell")) * self.cells
        self.v_full = P("battery.v_cell_full") * self.cells
        self.v_end = P("battery.v_cell_end") * self.cells

    def ocv(self, soc):
        """Open-circuit (resting) pack voltage at state of charge soc (0..1)."""
        return np.interp(soc, self.soc_tab, self.ocv_tab)

    def v_terminal_for_power(self, ocv, P_elec):
        """Terminal voltage when the load draws power P_elec. Raises if the pack can't supply it."""
        disc = ocv ** 2 - 4.0 * P_elec * self.R
        if np.any(disc < 0):
            raise ValueError("power demand exceeds what the pack can deliver through R")
        return 0.5 * (ocv + np.sqrt(disc))

    def full_throttle(self, ocv, thrust_map, rho):
        """Self-consistent full-throttle point: V = OCV - R * I_max(V).

        Returns (T_max [N], V_terminal [V], I [A]).
        """
        def f(V):
            return V - ocv + self.R * thrust_map.p_max(V, rho) / V
        V = brentq(f, 0.3 * ocv, ocv)
        I = thrust_map.p_max(V, rho) / V
        return thrust_map.t_max(V, rho), V, I
