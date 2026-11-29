"""Local invariants along a stratum, and the minimal Whitney stratification.

Every local invariant is evaluated at a general point of an irreducible V(X) inside V(Y): Helmer finds
such a point over a finite field, slices down to a curve germ there, and reads off lengths. The answers
are Monte Carlo (two random primes must agree) and need no rational point.

Run:  python3 examples/07_local_invariants.py
"""
import helmer

R = helmer.Ring("x, y, z")
umbrella = helmer.Ideal(R, ["y^2*z - x^2"])
axis = helmer.Ideal(R, ["x", "y"])
origin = helmer.Ideal(R, ["x", "y", "z"])

# Containment and the singular locus, without computing the singular locus.
print("z-axis inside the umbrella:", helmer.contained(axis, umbrella))
print("z-axis in its singular locus:", helmer.in_singular_locus(axis, umbrella))

# The Hilbert–Samuel multiplicity e_X(Y) of Y along X, which need not be a stratum.
print("multiplicity along the z-axis:", helmer.multiplicity(axis, umbrella))         # 2
print("multiplicity at the origin:", helmer.multiplicity(origin, umbrella))          # 2
print("multiplicity of a cone at its vertex:",
      helmer.multiplicity(origin, helmer.Ideal(R, ["x^3 + y^3 + z^3"])))             # 3

# Polar multiplicities: the sequence that detects Whitney's condition (Teissier). Along the axis the
# umbrella looks like a pair of planes; at the origin the polar curve appears.
print("polar sequence along the axis:", helmer.polar_sequence(axis, umbrella))
print("polar sequence at the origin:", helmer.polar_sequence(origin, umbrella))

# The local Euler obstruction (Lê–Teissier, from the polar sequence).
print("Euler obstruction along the axis:", helmer.euler_obstruction(axis, umbrella))
print("Euler obstruction at the origin:", helmer.euler_obstruction(origin, umbrella))

# Minimal Whitney stratifications. The polar route (random projections) is valid but may return strata
# that are not needed: here a random point of the axis. min_coarsen removes them with Teissier's
# criterion (equal polar sequences), as in Helmer–Mohr; whitney_stratify(..., minimal=True) does both.
fmt = lambda S: {d: [", ".join(P.gens) for P in L] for d, L in sorted(S.items()) if L}
helmer.set_seed(1)
S = helmer.whitney_stratify(umbrella, method="polar")
print("polar route:", fmt(S))
print("minimal:    ", fmt(helmer.min_coarsen(S)))
