# Changes

## Unreleased

* `milnor_number(f, point)` and `tjurina_number(f, point)`: local lengths at a rational point
  by the doubling search, with no global critical locus and no local standard basis. Against
  Singular's `milnor`/`tjurina` (local orderings, ℚ): about the same on easy germs (1–7 ms for
  both numbers, two primes each), and seconds where Singular did not finish in 300 s on germs
  with many higher-order terms. The global isolatedness test in local lengths now runs only if
  the search has not stopped by N = 4 s max deg, which also speeds up the test suite.

## 2.0.0 (2026-11-29)

Helmer is now a library for the geometry of singular varieties, not only their Whitney
stratifications. The 1.0 functions keep their signatures and answers (repeated variable names in a
ring are now rejected); everything below is new or faster.

* Second review: `NotIsolated` is a distinct exception (a Retry is no longer read as
  non-isolatedness), and the local-length search has no length cap; staircases are counted by
  slicing in the last variable (recursion depth = number of variables, not degree: x^5000 and
  x^200 + y^300, μ = 59501, now run); the dual of ℙᴺ is (−1, 0).
* Global polar degrees in kernel coordinates (μ · JR · B = 0) instead of maximal minors:
  11× faster on ℙ² × ℙ³ ⊂ ℙ¹¹ and on G(2, 5), same answers.
* `ed_degree` and `ml_degree` gain `method="euler"`: Maxim–Rodriguez–Wang and
  Budur–Wang / Rodriguez–Wang via Euler obstructions, tested against the Lagrange route.
* Fixes from an external review, each reproduced first and now a regression test:
  `segre_class` on a Y with components of several dimensions (Fulton, Lemma 4.2: split into
  components with their multiplicities); `multiplicity` on such Y; local lengths no longer stop
  at 64 (x^65 was reported non-isolated), using a doubling search on (z_i^N) with an
  isolatedness test; pushforwards to a line whose coordinate shares a source name; repeated
  variable names are rejected; degree and class arithmetic is overflow-checked.
* Segre classes parametrise linear sections instead of adding linear equations, and skip
  projective degrees that vanish for dimension reasons; Aluffi's formula uses the squarefree
  part. Euler integrals and pushforwards of constructible functions compute χ by Aluffi's
  formula for hypersurfaces.
* Polar degrees of projective varieties, dual varieties (dimension, degree, defect), and
  Euclidean distance and maximum likelihood degrees, all as critical-point counts modulo random
  primes: `projective_polar_degrees`, `dual_variety_degree`, `generic_ed_degree`, `ed_degree`,
  `ml_degree`. Checked on general plane curves (class, ED degree d², ML degree d² + d by Huh's
  theorem), singular cubics, the twisted cubic, Eckart–Young, and the ML degree 10 of 3×3
  matrices of rank ≤ 2.
* Segre classes in ℙᴺ: `segre_class(X, Y)` and `projective_degrees(X, Y)` (Macaulay2
  `SegreClasses`), from projective degrees by Fulton's blow-up formula (Aluffi,
  Harris–Helmer), each a zero-dimensional length modulo random primes. Consequences:
  `chern_fulton_class`, `milnor_class`, and CSM classes without a stratification —
  `hypersurface_csm_class` (Aluffi's formula), `affine_hypersurface_csm_class` and
  `csm_class_inclusion_exclusion`; `csm_class` gains `method=` and uses Aluffi's formula for
  every hypersurface (0.01 s against 27 s for the 3×3 determinantal cubic in ℙ⁸, 0.7 s against
  125 s for Briançon–Speder in 𝔸⁴, same answers). Checked against closed forms,
  Macaulay2's documented example, `multiplicity`, Milnor numbers and the stratification route.
* Minimal Whitney stratifications: `min_coarsen` and `whitney_stratify(..., minimal=True)`
  (Macaulay2 `minCoarsenWS`), by Teissier's polar criterion. On every affine benchmark the
  polar route's stratification (random extra strata) and the conormal route's coarsen to the
  same answer; the M2 results recorded for [HM] X₂ and Example 1.1 are reproduced. Three
  defects of `minCoarsenWS` 2.23 are avoided (README, "Differences").
* Local invariants at a general point, computed over F_p on curve germs cut out by slices
  through one general F_p-point (Monte Carlo, two agreeing runs): `multiplicity` (Samuel
  multiplicity, any X ⊆ Y; no Segre classes needed), `polar_sequence`, `polar_multiplicity`,
  `in_singular_locus`, and `contained` (V(X) ⊆ V(Y)).
* Lê numbers (Massey), Euler characteristics of Milnor fibres and Teissier's μ* at a
  general point of a subvariety: `le_numbers`, `milnor_fibre_euler_characteristic`,
  `sectional_milnor_numbers`; nearby and vanishing cycles of the constant function as
  constructible functions: `nearby_cycles`, `vanishing_cycles`. Local lengths on polar
  curve germs in generic slices; checked against global fibres of weighted-homogeneous f,
  Kouchnirenko's formula (Briançon–Speder) and Massey's Lê cycles = CC(φ_f).
* Constructible functions and Euler calculus (`ConstructibleFunction`, `indicator`,
  `from_strata`, `euler_obstruction_function`): canonical ℤ-combinations of indicators of
  irreducible closed subvarieties; arithmetic, Euler integrals, pullback, Euler-obstruction
  decomposition and characteristic cycles, and pushforward along polynomial maps, including
  maps to a line that are non-proper over every value (atypical values at infinity, as for
  Broughton's polynomial, via charts of the closure of the graph). New: `critical_values`,
  `image_closure`, `Poly.compose`.
* Euler obstructions, characteristic cycles and Chern classes of strata: `chern_classes`
  (per stratum: χ, CSM class, Chern–Mather class, CC multiplicity), `euler_characteristic`,
  `csm_class`, `euler_obstruction_matrix` and `cc_multiplicities` (M2 `eulerObsMatrix`,
  `multCC`), `euler_obstruction`, `global_polar_degrees`, `global_euler_obstruction`. Local
  Euler obstructions by Lê–Teissier from polar sequences; Euler characteristics of all strata
  from global polar degrees (Seade–Tibăr–Verjovsky) by the unitriangular Euler-obstruction
  matrix; CSM and Chern–Mather classes from general linear sections by Schürmann's
  transversality theorem. No Segre classes; affine and projective.
* `whitney_filtration`: the closed dimension filtration, deferring prime decomposition
  (reduced complete intersections kept whole by Serre's criterion, finite loci made radical
  by Seidenberg's lemma, Whitney failures along curves bounded by affine-linear symmetries).
  Mechanisms such as the pinned five-bar and the rotating four-bar go from minutes to
  milliseconds. Chart saturations also prune their bases to minimal leading monomials.
* Internals: a mod-p layer over msolve's F4 and FLINT's `nmod_mpoly` (`helmer/modp.hpp`).

## 1.0.0 (2026-11-25)

First release.

* `whitney_stratify` (conormal and polar routes), `map_stratify`, `non_proper_set`, `conormal`,
  `polar_varieties`: the Whitney-stratification functions of Martin Helmer's Macaulay2 package
  `WhitneyStratifications` 2.23 (with `AssocPrimes=>false`), checked against it on its documentation
  examples and the benchmarks of Helmer–Mohr.
* The algebra they rest on, without Macaulay2: Gröbner bases over ℚ (msolve's F4, multi-modular), dimension,
  elimination, saturation, intersection, and minimal primes certified prime.
* Speed: hyperplane charts and single-minor saturation for conormal varieties, squarefree saturation, the
  reduced variety for singular loci, free translation directions split off before stratifying. On the
  Helmer–Mohr benchmarks, 38× to 5000× faster than the Macaulay2 package.
* Certified ideal membership and elimination (`certify_membership`, `verify_membership`,
  `eliminate_certified`): cofactor identities checked exactly over ℚ.
* The `helmer` command, a C++ example, six Python examples, and `docs/API.md`.
* Binary wheels for Linux (x86-64) and macOS 15 or later (arm64, x86-64), CPython 3.9–3.13, with GMP, MPFR, FLINT and
  msolve bundled and built without CPU-specific instructions.
