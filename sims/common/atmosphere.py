"""Air density and gravity for the flying site (Sabaneta, 1550 m).

The student already computed the densities, so we look them up rather than
re-deriving them from a standard atmosphere.
"""
from .params import P


def gravity():
    """Local gravity g [m/s^2]."""
    return P("environment.gravity")


def density(temp_c=20):
    """Air density rho [kg/m^3] in the flying room at 20 C or 24 C."""
    table = {20: P("environment.rho_20C"), 24: P("environment.rho_24C")}
    if temp_c not in table:
        raise ValueError("only the 20 C and 24 C cases are in params.yaml")
    return table[temp_c]


def density_ratio(rho):
    """sigma = rho / rho_sea_level. Thrust at fixed RPM scales with sigma."""
    return rho / P("environment.rho_sea_level")
