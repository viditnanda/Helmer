"""Lê numbers, Milnor fibres, sectional Milnor numbers and nearby/vanishing cycles.

Independent checks: for weighted-homogeneous f the Milnor fibre at the origin is the global
fibre f^{-1}(1), whose Euler characteristic chern_classes computes by unrelated means;
mu* of Briançon–Speder against Kouchnirenko's formula; the characteristic cycle of the
vanishing cycles (from Euler obstructions) against the Lê cycles.
"""
import pytest
import helmer
from helmer import Ideal, Ring


@pytest.fixture(autouse=True)
def seed():
    helmer.set_seed(1)


R3 = Ring("x,y,z")
O3 = Ideal(R3, ["x", "y", "z"])


def test_isolated_singularities():
    R2 = Ring("x,y")
    assert helmer.le_numbers("x^3+y^4", Ideal(R2, ["x", "y"])) == [6]
    assert helmer.le_numbers("x^2+y^2+z^2", O3) == [1]
    assert helmer.milnor_fibre_euler_characteristic("x^2+y^2+z^2", O3) == 2  # S^2
    assert helmer.le_numbers("x^2+y^2+z^2", Ideal(R3, ["x-1", "y", "z^2+1"])) == []  # smooth point


def test_transversal_a1_along_an_axis():
    R = Ring("x,y,t")
    axis = Ideal(R, ["x", "y"])
    assert helmer.le_numbers("x^2+y^2", axis) == [0, 1]
    assert helmer.milnor_fibre_euler_characteristic("x^2+y^2", axis) == 0


@pytest.mark.parametrize("f,le", [
    ("x*y*z", [2, 3]),
    ("z*(x^2+y^2-z^2)", [4, 2]),
    ("x^2*y^2+y^2*z^2+z^2*x^2", [18, 3]),
    ("(x^2+y^2)*(x^2+y^2+z^2)", [6, 7]),
    ("x^3+y^3+z^3", [8]),
    ("x*y*(x+y)*(x-y)", [0, 9]),
    ("x^2*z+y^3", [4, 2]),
])
def test_homogeneous_milnor_fibre_is_the_global_fibre(f, le):
    assert helmer.le_numbers(f, O3) == le
    assert helmer.milnor_fibre_euler_characteristic(f, O3) == \
        helmer.euler_characteristic(Ideal(R3, [f + "-1"]))


def test_briancon_speder_mu_star_jump():
    # Kouchnirenko on a general plane: Newton polygon (5,0),(1,6),(0,8) for t != 0
    # (mu^(2) = 2*19 - 13 + 1 = 26) and (5,0),(0,8) for t = 0 (2*20 - 13 + 1 = 28).
    assert helmer.sectional_milnor_numbers("x^5+y^7*z+z^15+3*x*y^6", O3) == [1, 4, 26, 364]
    assert helmer.sectional_milnor_numbers("x^5+y^7*z+z^15", O3) == [1, 4, 28, 364]


def test_family_is_mu_constant():
    # small Briançon–Speder family: the Lê numbers do not jump at the origin (mu-constant,
    # topologically trivial) although the origin is a Whitney stratum
    R = Ring("x,y,z,t")
    F = "x^3+y^4*z+z^9+t*x*y^3"
    assert helmer.le_numbers(F, Ideal(R, ["x", "y", "z"])) == \
        helmer.le_numbers(F, Ideal(R, ["x", "y", "z", "t"]))


def test_nearby_and_vanishing_cycles_of_xyz():
    psi = helmer.nearby_cycles("x*y*z", R3)
    S = helmer.whitney_stratify(Ideal(R3, ["x*y*z"]))
    assert psi.on(S) == {0: [0], 1: [0, 0, 0], 2: [1, 1, 1]}
    phi = helmer.vanishing_cycles("x*y*z", R3)
    cc = phi.characteristic_cycle()
    # Massey: CC of the vanishing cycles is carried by the Lê cycles: the three axes
    # (lambda^1 = 3) and the origin with multiplicity lambda^0 = 2
    assert cc == {Ideal(R3, ["x", "y"]): 1, Ideal(R3, ["x", "z"]): 1, Ideal(R3, ["y", "z"]): 1, O3: 2}


def test_nearby_cycles_of_a_cone():
    psi = helmer.nearby_cycles("x^2+y^2-z^2", R3)
    assert psi.value(O3) == 2 and psi.value(Ideal(R3, ["x^2+y^2-z^2"])) == 1


@pytest.mark.parametrize("k", [65, 300])
def test_high_milnor_numbers_are_isolated(k):
    # the local length used to stop after 64 steps and report x^65 as non-isolated
    R = helmer.Ring("x")
    assert helmer.sectional_milnor_numbers(helmer.Poly(R, f"x^{k}"), helmer.Ideal(R, ["x"])) == [1, k - 1]


@pytest.mark.parametrize("ring,f,mu,tau", [
    ("x,y", "x^5+y^5+x^2*y^2", 11, 10),       # not quasi-homogeneous: mu > tau
    ("x,y", "x^4+y^5+x^2*y^3", 12, 11),
    ("x,y,z", "x^4+y^5+z^6+x^2*y^2*z", 60, 51),
    ("x,y", "x^200+y^300", 59501, 59501),
])
def test_milnor_and_tjurina_numbers(ring, f, mu, tau):
    R = helmer.Ring(ring)
    P = helmer.Poly(R, f)
    assert helmer.milnor_number(P) == mu
    assert helmer.tjurina_number(P) == tau


def test_milnor_number_at_a_point_and_failures():
    R = helmer.Ring("x,y")
    # the A_2 point of y^2 = (x - 1)^3 at (1, 0), and a smooth point
    assert helmer.milnor_number(helmer.Poly(R, "y^2-(x-1)^3"), [1, 0]) == 2
    assert helmer.milnor_number(helmer.Poly(R, "y^2-(x-1)^3"), [2, 1]) == 0
    with pytest.raises(ValueError):
        helmer.milnor_number(helmer.Poly(helmer.Ring("x,y,z"), "x*y"))
