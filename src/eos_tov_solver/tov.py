"""Tolman-Oppenheimer-Volkoff solver.

Hydrostatic equilibrium for a static, spherically symmetric star in general
relativity. With G = c = 1 and every quantity carrying units of a power of
length,

    dm/dr = 4 pi r^2 eps
    dp/dr = -(eps + p) (m + 4 pi r^3 p) / (r (r - 2 m))

Inside the integrator everything is geometrized: radii and masses in km,
pressure and energy density in km^-2. The caller works in MeV/fm^3 and
solar masses; conversion happens at the boundary.
"""

import numpy as np
from scipy.integrate import solve_ivp

# --- unit conversions ------------------------------------------------------
#
# MEV_FM3_TO_INV_KM2 = (MeV -> J) / (fm -> m)^3 * G / c^4 * (km -> m)^2
# M_SUN_KM           = G M_sun / c^2

MEV_FM3_TO_INV_KM2 = 1.3238e-6
M_SUN_KM = 1.476625

FOUR_PI = 4.0 * np.pi


def polytrope(pressure, kappa, gamma):
    """Energy density of the polytrope p = kappa * eps^gamma, inverted.

    Pressure and energy density both in MeV/fm^3.

    This is the "energy polytrope", not the thermodynamically complete
    p = K n^gamma. It carries no baryon number and no chemical potential,
    which is fine here: the TOV equations only ever ask for eps(p).

    The pressure is clamped at zero because an adaptive integrator will
    happily probe a step just past the surface, where a fractional power of
    a negative number is NaN -- which then poisons the step-size controller
    instead of simply ending the star.
    """
    return (np.maximum(pressure, 0.0) / kappa) ** (1.0 / gamma)


def solve_tov(energy_density, central_pressure, surface_pressure=1e-10):
    """Integrate outwards from the centre until the pressure vanishes.

    Parameters
    ----------
    energy_density : callable
        eps(p), both in MeV/fm^3.
    central_pressure : float
        MeV/fm^3.
    surface_pressure : float
        Pressure defining the surface, MeV/fm^3. The star formally ends
        where p = 0, but eps(p) is usually singular or undefined there, so
        the integration stops at a small finite value instead.

    Returns
    -------
    radius : float
        km.
    mass : float
        Solar masses.
    """
    # Work in geometrized units from here on.
    def eps_geom(p_geom):
        p = p_geom / MEV_FM3_TO_INV_KM2
        return energy_density(p) * MEV_FM3_TO_INV_KM2

    def rhs(r, y):
        p, m = y
        eps = eps_geom(p)
        dp_dr = -(eps + p) * (m + FOUR_PI * r**3 * p) / (r * (r - 2.0 * m))
        dm_dr = FOUR_PI * r**2 * eps
        return [dp_dr, dm_dr]

    p_surface = surface_pressure * MEV_FM3_TO_INV_KM2

    def reached_surface(r, y):
        return y[0] - p_surface

    reached_surface.terminal = True
    reached_surface.direction = -1.0

    # The centre is a coordinate singularity -- both equations divide by r --
    # so start a little way out, using the leading behaviour of the solution:
    #     m(r) = (4/3) pi eps_c r^3,   p(r) = p_c + O(r^2)
    p_c = central_pressure * MEV_FM3_TO_INV_KM2
    eps_c = eps_geom(p_c)

    r0 = 1e-4
    y0 = [p_c, (FOUR_PI / 3.0) * eps_c * r0**3]

    solution = solve_ivp(
        rhs,
        (r0, 100.0),
        y0,
        events=reached_surface,
        method="DOP853",
        rtol=1e-8,
        atol=1e-16,
    )

    if solution.t_events[0].size == 0:
        raise RuntimeError(
            f"no surface found for p_c = {central_pressure:g} MeV/fm^3"
        )

    radius = solution.t_events[0][0]
    mass_km = solution.y_events[0][0][1]

    return radius, mass_km / M_SUN_KM