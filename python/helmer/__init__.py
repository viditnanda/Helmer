"""Helmer: Whitney stratifications of real and complex algebraic varieties.

Named in memory of Martin Helmer, whose Macaulay2 package
WhitneyStratifications this library reimplements in C++.
"""
from ._helmer import (Ring, Poly, Ideal, minimal_primes, eliminate, saturate,
                      intersect, conormal, whitney_stratify, whitney_filtration, map_stratify,
                      non_proper_set, polar_varieties, set_seed, stats,
                      certify_membership, verify_membership, eliminate_certified,
                      multiplicity, contained, in_singular_locus, polar_sequence,
                      polar_multiplicity, min_coarsen,
                      euler_obstruction, global_polar_degrees, global_euler_obstruction,
                      euler_obstruction_matrix, cc_multiplicities, chern_classes,
                      le_numbers, milnor_fibre_euler_characteristic,
                      sectional_milnor_numbers,
                      projective_degrees, segre_class, chern_fulton_class,
                      hypersurface_csm_class, affine_hypersurface_csm_class,
                      csm_class_inclusion_exclusion,
                      projective_polar_degrees, milnor_number, tjurina_number)
from ._helmer import ed_degree as _ed_degree_lagrange, ml_degree as _ml_degree_lagrange

__all__ = ["Ring", "Poly", "Ideal", "minimal_primes", "eliminate", "saturate",
           "intersect", "conormal", "whitney_stratify", "whitney_filtration", "map_stratify",
           "non_proper_set", "polar_varieties", "set_seed", "stats",
           "certify_membership", "verify_membership", "eliminate_certified",
           "multiplicity", "contained", "in_singular_locus", "polar_sequence",
           "polar_multiplicity", "min_coarsen",
           "euler_obstruction", "global_polar_degrees", "global_euler_obstruction",
           "euler_obstruction_matrix", "cc_multiplicities", "chern_classes",
           "euler_characteristic", "csm_class",
           "le_numbers", "milnor_fibre_euler_characteristic", "sectional_milnor_numbers",
           "projective_degrees", "segre_class", "chern_fulton_class", "milnor_class",
           "hypersurface_csm_class", "affine_hypersurface_csm_class",
           "csm_class_inclusion_exclusion",
           "projective_polar_degrees", "ed_degree", "ml_degree", "dual_variety_degree",
           "generic_ed_degree", "milnor_number", "tjurina_number"]
__version__ = "2.0.0"


def _strata(ideal, projective):
    return whitney_stratify(ideal, projective=projective)


def euler_characteristic(ideal, projective=False, trials=2, method="auto"):
    """chi of V(ideal) (affine or projective): the degree of the dimension-0 part of its CSM
    class; `method` as in csm_class (Aluffi's formula for hypersurfaces by default)."""
    return csm_class(ideal, projective=projective, trials=trials, method=method)[0]


def csm_class(ideal, projective=False, trials=2, method="auto"):
    """The Chern-Schwartz-MacPherson class of V(ideal) in A_*(P^N) as [a_0, ..., a_N]
    (a_k = degree of the dimension-k part); an affine variety is taken in A^N ⊂ P^N.

    method: "strata" (from a Whitney stratification), "segre" (Aluffi's formula for a
    hypersurface, inclusion-exclusion over the generators otherwise), or "auto" ("segre"
    for a hypersurface, else "strata")."""
    if method == "auto":
        hypersurface = sum(1 for g in ideal.gens if g.strip() != "0") == 1
        method = "segre" if hypersurface else "strata"
    if method == "segre":
        return csm_class_inclusion_exclusion(ideal, projective=projective, trials=trials)
    if method != "strata":
        raise ValueError(f"csm_class: unknown method {method!r}")
    D = chern_classes(_strata(ideal, projective), projective=projective, trials=trials)
    total = [0] * (D["ambient"] + 1)
    for classes in D["csm"].values():
        for c in classes:
            total = [a + b for a, b in zip(total, c)]
    return total


def dual_variety_degree(ideal, trials=2):
    """(dimension, degree) of the projective dual of V(ideal) (homogeneous, radical, pure
    dimension), from the polar degrees: the first nonzero delta_k is the degree of the dual,
    of dimension N - 1 - k. The dual of P^N is empty: (-1, 0)."""
    delta = projective_polar_degrees(ideal, trials=trials)
    k = next(i for i, v in enumerate(delta) if v)
    dim = ideal.ring.nvars - 2 - k
    return (dim, delta[k]) if dim >= 0 else (-1, 0)


def _eu_integral_off(V, avoid, trials):
    """(-1)^dim V * integral of Eu_V over V(V) minus V(V + avoid), for a prime ideal V."""
    from .constructible import euler_obstruction_function, indicator
    eu = euler_obstruction_function(V, trials=trials)
    cut = Ideal(V.ring, list(V.gens) + [str(avoid)])
    total = eu.integral(trials=trials) - (eu * indicator(cut)).integral(trials=trials)
    d = V.dim()
    return total if d % 2 == 0 else -total


def ed_degree(Z, trials=2, method="lagrange"):
    """Euclidean distance degree of V(Z) (radical, pure dimension): critical points of the
    squared distance to a general point u on the regular locus; a homogeneous Z gives the ED
    degree of the cone, i.e. of the projective variety.

    method: "lagrange" (critical points by Lagrange multipliers, in C++), or "euler"
    (Maxim–Rodriguez–Wang: (-1)^dim Z times the integral of Eu_Z over the complement of the
    isotropic quadric sum (x_i - u_i)^2 = 0; Z prime; needs a Whitney stratification)."""
    if method == "lagrange":
        return _ed_degree_lagrange(Z, trials=trials)
    if method != "euler":
        raise ValueError(f"ed_degree: unknown method {method!r}")
    import random
    rng = random.Random()
    q = "+".join(f"({x}-({rng.randint(-97, 97)}))^2" for x in Z.ring.variables)
    return _eu_integral_off(Z, Poly(Z.ring, q), trials)


def ml_degree(X, trials=2, method="lagrange"):
    """Maximum likelihood degree of the projective variety V(X) (homogeneous, radical, pure
    dimension): critical points of the likelihood function for general data on the regular
    part off the coordinate hyperplanes and V(sum x_i).

    method: "lagrange" (critical points by Lagrange multipliers, in C++), or "euler"
    (Budur–Wang, Rodriguez–Wang: (-1)^dim X times the integral of Eu_X over the very affine
    part, computed in the chart sum x_i = 1; X prime; needs a Whitney stratification)."""
    if method == "lagrange":
        return _ml_degree_lagrange(X, trials=trials)
    if method != "euler":
        raise ValueError(f"ml_degree: unknown method {method!r}")
    xs = X.ring.variables
    chart = Ideal(X.ring, list(X.gens) + ["+".join(xs) + "-1"])
    return _eu_integral_off(chart, Poly(X.ring, "*".join(xs)), trials)


def generic_ed_degree(ideal, trials=2):
    """ED degree of the projective variety V(ideal) after a general change of coordinates:
    the sum of its polar degrees (Draisma–Horobeţ–Ottaviani–Sturmfels–Thomas, Thm 5.4)."""
    return sum(projective_polar_degrees(ideal, trials=trials))


def milnor_class(ideal, trials=2, method="auto"):
    """Milnor class (-1)^dim X (c_F(X) - c_SM(X)) of the projective scheme X = V(ideal), as
    degrees [M_0, ..., M_N] by dimension (Brasselet–Lehmann–Seade–Suwa sign; for a hypersurface
    with isolated singularities it is sum_p mu_p [p]). Supported on the singular locus. `method`
    is passed to csm_class."""
    cf = chern_fulton_class(ideal, trials=trials)
    csm = csm_class(ideal, projective=True, trials=trials, method=method)
    dim = max(k for k, a in enumerate(cf) if a != 0)  # top part of c_F is [X]
    sign = -1 if dim % 2 else 1
    return [sign * (a - b) for a, b in zip(cf, csm)]


from . import constructible
from .constructible import (ConstructibleFunction, indicator, from_strata,
                            euler_obstruction_function, nearby_cycles, vanishing_cycles)

_set_seed_compiled = set_seed


def set_seed(seed):
    """Seed Helmer's random choices (Gröbner primes, slices, and the random linear
    sections used by constructible-function pushforward)."""
    _set_seed_compiled(seed)
    constructible._rng.seed(seed)


__all__ += ["ConstructibleFunction", "indicator", "from_strata", "euler_obstruction_function",
            "nearby_cycles", "vanishing_cycles"]
