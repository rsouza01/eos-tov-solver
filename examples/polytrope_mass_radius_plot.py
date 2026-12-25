"""Mass-radius diagram for a family of polytropes.

    pip install -e '.[plot]'
    python examples/mass_radius_plot.py

Writes mass_radius.png next to wherever you run it.

Each curve is one equation of state, swept over central pressure. The solid
part is the stable branch, where mass still rises with central pressure; the
dotted part past the maximum is unstable to radial collapse. The circle marks
the maximum mass.
"""

import matplotlib.pyplot as plt
import numpy as np

from eos_tov_solver.tov import M_SUN_KM
from eos_tov_solver import polytrope, solve_tov

GAMMA = 2.0
KAPPAS = [1e-4, 2e-4, 4e-4]

# Categorical slots 1-3, in fixed order.
COLOURS = ["#257de0", "#f47230", "#00b894"]

TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"

CENTRAL_PRESSURES = np.logspace(0.5, 3.6, 70)

VERBOSE=False

def sequence(kappa):
    """Radii and masses for one equation of state, over central pressure."""
    radii, masses = [], []
    for p_c in CENTRAL_PRESSURES:
        try:
            radius, mass = solve_tov(lambda p: polytrope(p, kappa, GAMMA), p_c)
            compactness = 2.0 * mass * M_SUN_KM / radius
            if VERBOSE:
                print(f"{p_c:13.1f} {radius:10.3f} {mass:11.4f} {compactness:11.4f}")

        except RuntimeError:
            continue
        radii.append(radius)
        masses.append(mass)
    return np.array(radii), np.array(masses)


def main():
    figure, axes = plt.subplots(figsize=(7.0, 5.2))

    for kappa, colour in zip(KAPPAS, COLOURS, strict=True):
        radius, mass = sequence(kappa)
        peak = int(mass.argmax())

        axes.plot(radius[: peak + 1], mass[: peak + 1], color=colour, linewidth=2.0)
        axes.plot(
            radius[peak:], mass[peak:],
            color=colour, linewidth=2.0, linestyle=":", alpha=0.7,
        )
        axes.plot(
            radius[peak], mass[peak], "o",
            color=colour, markersize=8, markeredgecolor="white", markeredgewidth=1.5,
            zorder=5,
        )

        # Direct label at the stable end of the curve, in text ink: the line
        # beside it carries the identity, so no legend is needed.
        axes.annotate(
            f"K = {kappa:g}",
            xy=(radius[0], mass[0]),
            xytext=(6, 2),
            textcoords="offset points",
            color=TEXT_PRIMARY,
            fontsize=10,
            va="bottom",
        )

        print(f"K = {kappa:<8g} M_max = {mass[peak]:.3f} Msun "
              f"at R = {radius[peak]:.2f} km")

    axes.set_xlabel("radius  [km]", color=TEXT_SECONDARY)
    axes.set_ylabel(r"gravitational mass  [$M_\odot$]", color=TEXT_SECONDARY)
    axes.set_title(rf"Polytropes, $\Gamma$ = {GAMMA:g}", color=TEXT_PRIMARY)

    # Leave room on the right so the direct labels are not clipped.
    axes.margins(x=0.12)

    axes.grid(alpha=0.15, linewidth=0.6)
    axes.spines[["top", "right"]].set_visible(False)
    axes.spines[["left", "bottom"]].set_color(TEXT_SECONDARY)
    axes.tick_params(colors=TEXT_SECONDARY)

    figure.tight_layout()
    figure.savefig("mass_radius.png", dpi=160)
    print("wrote mass_radius.png")


if __name__ == "__main__":
    main()
