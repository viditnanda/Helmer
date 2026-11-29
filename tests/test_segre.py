"""Segre classes, projective degrees, Chern–Fulton and Milnor classes, and CSM classes by
Aluffi's formula.

Closed forms (points, hypersurfaces, smooth curves via c(N)^{-1}), Macaulay2's documented
example (three concurrent coordinate lines in P^3), Fulton's multiplicity statement for the
top-dimensional part, c_F = c_SM for smooth schemes, Milnor numbers of plane curves, and the
Aluffi route against the stratification route for CSM classes.
"""
import itertools

import pytest
import helmer
from helmer import Ideal, Poly, Ring


def ideal(R, *g):
    return Ideal(R, list(g))


@pytest.fixture(autouse=True)
def seed():
    helmer.set_seed(1)


P2 = "x,y,z"
P3 = "x,y,z,w"
TWISTED_CUBIC = ("x*z-y^2", "y*w-z^2", "x*w-y*z")


@pytest.mark.parametrize("gens,Y,expected", [
    ((P2, "x", "y"), None, [1, 0, 0]),                    # a point
    ((P2, "x^2+y^2+z^2"), None, [-4, 2, 0]),              # divisor: 2H/(1+2H)
    ((P2, "x^2", "y"), None, [2, 0, 0]),                  # complete intersection: [X]
    ((P2, "x", "y"), "y^2*z-x^3", [2, 0, 0]),             # cusp: e = 2
    ((P2, "x"), "x*y", [1, 1, 0]),                        # a component of Y inside X
    ((P3, *TWISTED_CUBIC), None, [-10, 3, 0, 0]),         # [X] - c_1(N), c_1(N) = 10
    ((P3, "x*y", "y*z", "x*z"), None, [-10, 3, 0, 0]),    # Macaulay2's segre example
    ((P3, "x", "y", "z"), "x^2+y^2+z^2", [2, 0, 0, 0]),   # vertex of a quadric cone
])
def test_segre_closed_forms(gens, Y, expected):
    R = Ring(gens[0])
    YI = None if Y is None else ideal(R, Y)
    assert helmer.segre_class(ideal(R, *gens[1:]), YI) == expected


def test_top_part_is_multiplicity_times_degree():
    R = Ring(P3)
    X, Y = ideal(R, "x", "y"), ideal(R, "y^2*w-x^2*z")  # singular line of the umbrella
    assert helmer.segre_class(X, Y)[1] == helmer.multiplicity(X, Y) * 1 == 2


def test_projective_degrees_of_standard_cremona():
    R = Ring(P2)
    assert helmer.projective_degrees(ideal(R, "y*z", "x*z", "x*y")) == [1, 2, 1]


def test_rational_normal_quartic():
    R = Ring("x0,x1,x2,x3,x4")
    x = [f"x{i}" for i in range(5)]
    M = [[x[0], x[1], x[2], x[3]], [x[1], x[2], x[3], x[4]]]
    X = ideal(R, *[f"{M[0][a]}*{M[1][b]}-{M[0][b]}*{M[1][a]}"
                   for a, b in itertools.combinations(range(4), 2)])
    assert helmer.segre_class(X) == [-18, 4, 0, 0, 0]          # c_1(N) = 5*4 - 2
    assert helmer.chern_fulton_class(X) == [2, 4, 0, 0, 0]     # = c_SM(P^1)


def test_chern_fulton_equals_csm_for_segre_variety():
    R = Ring(",".join(f"x{i}{j}" for i in range(3) for j in range(3)))
    v = lambda i, j: f"x{i}{j}"
    X = ideal(R, *[f"{v(a, c)}*{v(b, d)}-{v(a, d)}*{v(b, c)}"
                   for a, b in itertools.combinations(range(3), 2)
                   for c, d in itertools.combinations(range(3), 2)])
    cf = helmer.chern_fulton_class(X)
    assert cf == [9, 18, 24, 18, 6, 0, 0, 0, 0]  # P^2 x P^2 in P^8


@pytest.mark.parametrize("f,mu", [("y^2*z-x^3-x^2*z", 1), ("y^2*z-x^3", 2),
                                  ("x*y*z", 3), ("y^3*z-x^4", 6)])
def test_milnor_class_of_plane_curves(f, mu):
    # isolated singularities: M(X) = sum_p mu_p [p]
    R = Ring(P2)
    assert helmer.milnor_class(ideal(R, f)) == [mu, 0, 0]


@pytest.mark.parametrize("ring,f", [
    (P2, "x^2"), (P2, "y^2*z-x^3"), (P2, "x*y*z"), (P2, "x^5+y^5+z^5"),
    (P2, "(x^2+y^2+z^2)^2*x"),
    (P3, "y^2*w-x^2*z"), (P3, "x*y*z*w"), (P3, "x^3+y^3+z^3"),
    (P3, "x^2*y^2+y^2*z^2+z^2*x^2-2*x*y*z*w"),
])
def test_aluffi_csm_matches_stratification(ring, f):
    R = Ring(ring)
    a = helmer.hypersurface_csm_class(Poly(R, f))
    assert a == helmer.csm_class(ideal(R, f), projective=True, method="strata")
    assert a == helmer.csm_class(ideal(R, f), projective=True)  # auto picks Aluffi


def test_csm_inclusion_exclusion():
    R = Ring(P3)
    X = ideal(R, *TWISTED_CUBIC)
    assert helmer.csm_class(X, projective=True, method="segre") == [2, 3, 0, 0]
    assert helmer.csm_class(ideal(R, "x*y", "z"), projective=True, method="segre") == \
        helmer.csm_class(ideal(R, "x*y", "z"), projective=True, method="strata")


def test_inhomogeneous_input_rejected():
    R = Ring(P2)
    with pytest.raises(ValueError):
        helmer.segre_class(ideal(R, "x-1"))


@pytest.mark.parametrize("ring,f", [
    ("x,y", "y^2-x^3"), ("x,y", "x*y-1"), ("x", "x^3-x"), ("x,y,z", "x*y*z"),
    ("x,y,z", "y^2-x^2*z"), ("x,y,z", "x^3+y^3+z^3+x*y*z+1"),
    ("x,y,z", "x^2*y^2+y^2*z^2+z^2*x^2-2*x*y*z"),
])
def test_affine_aluffi_csm_matches_stratification(ring, f):
    R = Ring(ring)
    a = helmer.affine_hypersurface_csm_class(Poly(R, f))
    assert a == helmer.csm_class(ideal(R, f), method="strata")
    assert a == helmer.csm_class(ideal(R, f))  # auto picks Aluffi


def test_affine_inclusion_exclusion():
    R = Ring("x,y,z")
    X = ideal(R, "x*y", "z")
    assert helmer.csm_class(X, method="segre") == helmer.csm_class(X, method="strata") == [1, 2, 0, 0]


# Regressions from an external review (all confirmed before the fix).

@pytest.mark.parametrize("ring,X,Y,expected", [
    (P2, ("y", "z"), ("x*y", "x*z"), [1, 0, 0]),             # Y = line ⊔ point, X = point
    (P3, ("x", "y", "z"), ("w*x", "w*y"), [1, 0, 0, 0]),     # Y = plane ∪ line, X on the line
    (P2, ("x",), ("x^2*y", "x^2*z"), [0, 2, 0]),             # double line ⊂ X, plus a point
])
def test_segre_mixed_dimensional_ambient(ring, X, Y, expected):
    R = Ring(ring)
    assert helmer.segre_class(ideal(R, *X), ideal(R, *Y)) == expected


def test_multiplicity_on_mixed_dimensional_scheme():
    R = Ring(P2)
    assert helmer.multiplicity(ideal(R, "y", "z"), ideal(R, "x*y", "x*z")) == 1


def test_overflow_is_an_error():
    R = Ring(",".join(f"x{i}" for i in range(21)))
    with pytest.raises(OverflowError):
        helmer.segre_class(ideal(R, "x0^100"))  # degrees 100^k


def test_csm_uses_support():
    R = Ring(P3)
    assert helmer.hypersurface_csm_class(Poly(R, "x^1001*y^3")) == \
        helmer.csm_class(ideal(R, "x*y"), projective=True, method="strata")


def test_repeated_variable_names_rejected():
    with pytest.raises(ValueError):
        Ring("x,y,x")
