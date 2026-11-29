"""Characteristic classes of singular varieties: CSM, Chern–Mather, Segre, Chern–Fulton and Milnor.

A class in A_*(P^N) is returned as a list [a_0, ..., a_N]: a_k is the degree of its dimension-k part
(Macaulay2 prints the same class as sum a_k H^(N-k)). The dimension-0 part of a CSM class is the Euler
characteristic. Affine varieties are taken inside P^N.

Run:  python3 examples/08_characteristic_classes.py
"""
import helmer

P2 = helmer.Ring("x, y, z")
cusp = helmer.Ideal(P2, ["y^2*z - x^3"])
node = helmer.Ideal(P2, ["y^2*z - x^3 - x^2*z"])
smooth = helmer.Ideal(P2, ["x^3 + y^3 + z^3"])

# CSM classes and Euler characteristics. A smooth cubic is a torus (chi = 0); the cuspidal cubic is
# a sphere (chi = 2); the nodal cubic is a sphere with two points glued (chi = 1).
for name, X in [("smooth", smooth), ("nodal", node), ("cuspidal", cusp)]:
    print(f"{name} cubic: c_SM = {helmer.csm_class(X, projective=True)}, "
          f"chi = {helmer.euler_characteristic(X, projective=True)}")

# Two routes to the same class. For a hypersurface the default is Aluffi's formula, which needs only
# a Segre class; method="strata" goes through a Whitney stratification and Euler obstructions.
assert helmer.csm_class(cusp, projective=True) == helmer.csm_class(cusp, projective=True, method="strata")

# Per-stratum data from a stratification: chi of each open stratum, the Chern–Mather class of each
# closure, and the characteristic-cycle multiplicities.
S = helmer.whitney_stratify(cusp, projective=True)
D = helmer.chern_classes(S, projective=True)
print("cusp strata:", {d: [", ".join(P.gens) for P in L] for d, L in S.items()})
print("  chi of open strata:", D["euler"], " Chern–Mather:", D["chern_mather"], " CC:", D["cc"])

# Segre classes s(X, Y), here of the twisted cubic in P^3: [X] - c_1(N) with c_1(N) = 10.
P3 = helmer.Ring("x, y, z, w")
twisted = helmer.Ideal(P3, ["x*z - y^2", "y*w - z^2", "x*w - y*z"])
print("Segre class of the twisted cubic:", helmer.segre_class(twisted))           # [-10, 3, 0, 0]
print("Chern–Fulton class:", helmer.chern_fulton_class(twisted))                   # = c_SM, it is smooth

# The Milnor class (-1)^dim X (c_F - c_SM) is supported on the singular locus; for isolated
# hypersurface singularities it is the sum of the Milnor numbers.
print("Milnor class of the nodal cubic:", helmer.milnor_class(node))              # [1, 0, 0]
print("Milnor class of the cuspidal cubic:", helmer.milnor_class(cusp))           # [2, 0, 0]

# An affine hypersurface: the Briançon–Speder surface family, in one class.
A4 = helmer.Ring("x, y, z, t")
print("Briançon–Speder c_SM:", helmer.csm_class(helmer.Ideal(A4, ["z^5 + t*y^6*z + x*y^7 + x^15"])))
