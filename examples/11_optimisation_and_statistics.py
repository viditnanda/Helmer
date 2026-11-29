"""Polar degrees, dual varieties, and the algebraic complexity of optimisation.

The Euclidean distance degree counts the complex critical points of the distance from a general point
to a variety; the maximum likelihood degree counts those of the likelihood function of a statistical
model. Both are computed as critical-point counts (Lagrange multipliers), and both have a second route
through Euler obstructions.

Run:  python3 examples/11_optimisation_and_statistics.py
"""
import itertools

import helmer
from helmer import Ideal, Ring

# A circle has ED degree 2 (nearest and farthest point); a general ellipse has 4.
A2 = Ring("x, y")
print("ED degree of the circle:", helmer.ed_degree(Ideal(A2, ["x^2 + y^2 - 1"])))
print("ED degree of an ellipse:", helmer.ed_degree(Ideal(A2, ["x^2 + 4*y^2 - 1"])))
print("... through Euler obstructions:", helmer.ed_degree(Ideal(A2, ["x^2 + 4*y^2 - 1"]), method="euler"))

# Polar degrees and the dual variety of the twisted cubic: its dual is a quartic surface, and its
# generic ED degree is 4 + 3.
P3 = Ring("x, y, z, w")
twisted = Ideal(P3, ["x*z - y^2", "y*w - z^2", "x*w - y*z"])
print("polar degrees of the twisted cubic:", helmer.projective_polar_degrees(twisted))
print("its dual (dimension, degree):", helmer.dual_variety_degree(twisted))
print("ED degree, generic and actual:", helmer.generic_ed_degree(twisted), helmer.ed_degree(twisted))

# 3 x 3 matrices of rank <= 2. Eckart–Young: the nearest matrix of lower rank comes from the singular
# value decomposition, so the ED degree is 3. The ML degree of the same model is 10.
V = Ring(", ".join(f"x{i}{j}" for i in range(3) for j in range(3)))
det = " + ".join(
    f"({s})*x0{a}*x1{b}*x2{c}"
    for (a, b, c) in itertools.permutations(range(3))
    for s in [1 if sum(p < q for p, q in itertools.combinations((a, b, c), 2)) % 2 == 0 else -1])
X = Ideal(V, [det])
print("rank <= 2, 3 x 3: ED degree", helmer.ed_degree(X), ", ML degree", helmer.ml_degree(X))

# The independence model (2 x 2 matrices of rank 1) has ML degree 1: the MLE is rational.
print("independence model ML degree:", helmer.ml_degree(Ideal(P3, ["x*w - y*z"])))
