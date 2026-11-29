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
                      projective_polar_degrees, ed_degree, ml_degree)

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
           "generic_ed_degree"]
__version__ = "1.0.0"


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
    of dimension N - 1 - k."""
    delta = projective_polar_degrees(ideal, trials=trials)
    k = next(i for i, v in enumerate(delta) if v)
    return ideal.ring.nvars - 2 - k, delta[k]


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
