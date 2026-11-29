"""Polar degrees, dual varieties, ED and ML degrees.

Closed forms for general plane curves of degree d (class d(d-1), ED degree d^2, ML degree
d^2 + d from Huh's theorem: chi(C minus four lines) = 3d - d^2 - 4d), singular plane cubics,
the twisted cubic, linear spaces, the circle and ellipse, and two classical statistical
models: independence (ML degree 1) and 3x3 matrices of rank <= 2 (ML degree 10;
Eckart–Young ED degree 3).
"""
import itertools
import random

import pytest
import helmer
from helmer import Ideal, Ring


def ideal(R, *g):
    return Ideal(R, list(g))


@pytest.fixture(autouse=True)
def seed():
    helmer.set_seed(1)


def general_form(variables, d, rng):
    mons = itertools.combinations_with_replacement(variables, d)
    return "+".join(f"({rng.randint(1, 97) * rng.choice([-1, 1])})*" + "*".join(m) for m in mons)


@pytest.mark.parametrize("d", [2, 3, 4])
def test_general_plane_curve(d):
    R = Ring("x,y,z")
    X = ideal(R, general_form("xyz", d, random.Random(d)))
    assert helmer.projective_polar_degrees(X) == [d * (d - 1), d]
    assert helmer.dual_variety_degree(X) == (1, d * (d - 1))
    assert helmer.ed_degree(X) == helmer.generic_ed_degree(X) == d * d
    assert helmer.ml_degree(X) == d * d + d


@pytest.mark.parametrize("f,dual", [("y^2*z-x^3-x^2*z", 4), ("y^2*z-x^3", 3)])
def test_duals_of_singular_cubics(f, dual):
    R = Ring("x,y,z")
    assert helmer.dual_variety_degree(ideal(R, f)) == (1, dual)


def test_twisted_cubic_and_line():
    R = Ring("x,y,z,w")
    tc = ideal(R, "x*z-y^2", "y*w-z^2", "x*w-y*z")
    assert helmer.projective_polar_degrees(tc) == [4, 3]  # dual: quartic surface
    assert helmer.ed_degree(tc) == 7
    assert helmer.projective_polar_degrees(ideal(R, "x", "y")) == [0, 1]
    assert helmer.dual_variety_degree(ideal(R, "x", "y")) == (1, 1)  # the dual line


def test_general_quadric_surface():
    R = Ring("x,y,z,w")
    Q = ideal(R, general_form("xyzw", 2, random.Random(7)))
    assert helmer.projective_polar_degrees(Q) == [2, 2, 2]
    assert helmer.ed_degree(Q) == 6


def test_affine_ed_degrees():
    R = Ring("x,y")
    assert helmer.ed_degree(ideal(R, "x^2+y^2-1")) == 2   # circle: ED defect
    assert helmer.ed_degree(ideal(R, "x^2+4*y^2-1")) == 4  # ellipse


def test_statistical_models():
    assert helmer.ml_degree(ideal(Ring("x,y,z,w"), "x*w-y*z")) == 1  # independence model
    R = Ring(",".join(f"x{i}{j}" for i in range(3) for j in range(3)))
    v = lambda i, j: f"x{i}{j}"
    det = "+".join(f"({s})*{v(0, a)}*{v(1, b)}*{v(2, c)}"
                   for s, (a, b, c) in [(1, (0, 1, 2)), (-1, (0, 2, 1)), (-1, (1, 0, 2)),
                                        (1, (1, 2, 0)), (1, (2, 0, 1)), (-1, (2, 1, 0))])
    X = ideal(R, det)
    assert helmer.ml_degree(X) == 10  # Hoşten–Khetan–Sturmfels
    assert helmer.ed_degree(X) == 3   # Eckart–Young


# Competing routes: Lagrange multipliers against Euler obstructions (Maxim–Rodriguez–Wang
# for ED degrees, Budur–Wang / Rodriguez–Wang for ML degrees), on smooth and singular input.

@pytest.mark.parametrize("ring,f,ed", [
    ("x,y", "x^2+y^2-1", 2), ("x,y", "y^2-x^3", 4), ("x,y", "y^2-x^3-x^2", 5),
    ("x,y,z", "y^2-x^2*z", 7), ("x,y,z", "x*y*z-1", 12), ("x,y,z", "z^2-x^3-y^3", 11),
])
def test_ed_degree_routes_agree(ring, f, ed):
    R = Ring(ring)
    assert helmer.ed_degree(ideal(R, f)) == helmer.ed_degree(ideal(R, f), method="euler") == ed


@pytest.mark.parametrize("ring,f,ml", [
    ("x,y,z", "y^2*z-x^3-x^2*z", 4), ("x,y,z", "y^2*z-x^3", 3),
    ("x,y,z,w", "x*y*z+x*y*w+x*z*w+y*z*w", 4),   # Cayley's four-nodal cubic
    ("x,y,z,w", "x^2*z-y^2*w", 3), ("x,y,z,w", "x*w-y*z", 1),
])
def test_ml_degree_routes_agree(ring, f, ml):
    R = Ring(ring)
    assert helmer.ml_degree(ideal(R, f)) == helmer.ml_degree(ideal(R, f), method="euler") == ml


def test_dual_of_projective_space_is_empty():
    assert helmer.dual_variety_degree(ideal(Ring("x,y,z"), "0")) == (-1, 0)


def test_polar_degrees_of_segre_and_grassmannian():
    R = Ring(",".join(f"x{i}{j}" for i in range(2) for j in range(4)))
    v = lambda i, j: f"x{i}{j}"
    X = ideal(R, *[f"{v(0, a)}*{v(1, b)}-{v(0, b)}*{v(1, a)}"
                   for a, b in itertools.combinations(range(4), 2)])
    assert helmer.projective_polar_degrees(X) == [0, 0, 4, 6, 4]   # P^1 x P^3: self-dual
    names = [f"p{a}{b}" for a, b in itertools.combinations(range(5), 2)]
    P = lambda a, b: f"p{min(a, b)}{max(a, b)}"
    G = ideal(Ring(",".join(names)),
              *[f"{P(a, b)}*{P(c, d)}-{P(a, c)}*{P(b, d)}+{P(a, d)}*{P(b, c)}"
                for a, b, c, d in itertools.combinations(range(5), 4)])
    assert helmer.projective_polar_degrees(G) == [0, 0, 5, 10, 12, 10, 5]  # G(2,5)
    assert helmer.dual_variety_degree(G) == (6, 5)
