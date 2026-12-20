"""Mass-radius sequence for a Gamma = 2 polytrope.

    python examples/polytrope_sequence.py

The compactness column is 2GM/Rc^2, which Buchdahl's inequality bounds by
8/9 for any static star -- a free sanity check on every row.
"""

from eos_tov_solver import M_SUN_KM, polytrope, solve_tov

KAPPA = 2e-4
GAMMA = 2.0

CENTRAL_PRESSURES = [20.0, 50.0, 100.0, 200.0, 400.0, 800.0, 1600.0]


def main():
    def eos(pressure):
        return polytrope(pressure, kappa=KAPPA, gamma=GAMMA)

    print(f"polytrope  p = {KAPPA:g} eps^{GAMMA:g}")
    print("p_c [MeV/fm^3]     R [km]    M [Msun]    2GM/Rc^2")

    for p_c in CENTRAL_PRESSURES:
        radius, mass = solve_tov(eos, p_c)
        compactness = 2.0 * mass * M_SUN_KM / radius
        print(f"{p_c:13.1f} {radius:10.3f} {mass:11.4f} {compactness:11.4f}")


if __name__ == "__main__":
    main()