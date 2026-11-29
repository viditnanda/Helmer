"""Constructible functions and Euler calculus.

A constructible function is an integer combination of indicator functions of irreducible subvarieties.
They add and multiply pointwise, integrate against the Euler characteristic, and push forward along
polynomial maps ((f_* phi)(y) = integral of phi over the fibre over y).

Run:  python3 examples/09_constructible_functions.py
"""
import helmer
from helmer import Ideal, Poly, Ring, indicator, euler_obstruction_function, nearby_cycles

R = Ring("x, y")

# Indicators and Euler integrals: the union of the two axes is two lines glued at a point, chi = 1.
axes = indicator(Ideal(R, ["x*y"]))
print("1_{xy=0} =", axes, "  integral:", axes.integral())

# The Euler obstruction of the cusp y^2 = x^3, as a function: 1 on the smooth part, and the
# multiplicity 2 at the cusp (for curves, Eu is the multiplicity).
eu = euler_obstruction_function(Ideal(R, ["y^2 - x^3"]))
print("Eu of the cusp:", eu, "  at the origin:", eu.value(Ideal(R, ["x", "y"])))

# Pushforward: the Euler characteristic of the fibres of f(x, y) = x(xy - 1) (Broughton's example).
# f has no critical points, yet the fibre over 0 differs from the others: the topology changes at
# infinity. f_* 1 is the constant chi of a general fibre (C*, chi = 0) plus a jump at t = 0.
T = Ring("t")
print("f_* 1 for f = x(xy - 1):", indicator(Ideal(R, [])).push(["x*(x*y - 1)"], T))

# Nearby cycles: psi_f(1) is the Euler characteristic of the Milnor fibre at each point of V(f).
# For f = xyz it is 1 on the smooth part of the coordinate planes, and 0 along the axes (C* times a
# disc) and at the origin ((C*)^2).
S = Ring("x, y, z")
print("psi_f(1) for f = xyz:", nearby_cycles(Poly(S, "x*y*z"), S))
