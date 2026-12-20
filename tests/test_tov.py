import pytest

from eos_tov_solver import polytrope, solve_tov


def test_polytrope_star_is_plausible():
    radius, mass = solve_tov(lambda p: polytrope(p, 2e-4, 2.0), 200.0)
    assert radius == pytest.approx(11.17, abs=0.01)
    assert mass == pytest.approx(1.518, abs=0.001)