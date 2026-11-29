"""Hypersurface singularities: Milnor and Tjurina numbers, Lê numbers, Milnor fibres.

Run:  python3 examples/10_singularities.py
"""
import helmer
from helmer import Ideal, Poly, Ring

# Milnor and Tjurina numbers at a rational point (default: the origin), as local lengths. They differ
# exactly when f is not quasi-homogeneous (Saito).
R = Ring("x, y")
for f in ["x^5 + y^5", "x^5 + y^5 + x^2*y^2", "x^200 + y^300"]:
    P = Poly(R, f)
    print(f"{f}: mu = {helmer.milnor_number(P)}, tau = {helmer.tjurina_number(P)}")
print("A_2 point of y^2 = (x - 1)^3 at (1, 0):", helmer.milnor_number(Poly(R, "y^2 - (x - 1)^3"), [1, 0]))

# Non-isolated singularities have Lê numbers instead (Massey), at a general point of a stratum. For
# xyz, singular along the three axes: lambda = (2, 3) at the origin, and its Milnor fibre (C*)^2 has
# Euler characteristic 0.
S = Ring("x, y, z")
f = Poly(S, "x*y*z")
origin = Ideal(S, ["x", "y", "z"])
print("Le numbers of xyz at 0:", helmer.le_numbers(f, origin))
print("chi of its Milnor fibre:", helmer.milnor_fibre_euler_characteristic(f, origin))

# Teissier's mu*: the Milnor numbers (mu^(0), ..., mu^(n)) of general linear sections through the
# point; mu* is constant exactly along Whitney-equisingular families of isolated singularities.
g = Poly(S, "x^2 + y^3 + z^4")
print("mu* of x^2 + y^3 + z^4 at 0:", helmer.sectional_milnor_numbers(g, origin))
