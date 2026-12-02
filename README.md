# Helmer

**The computational intersection theory software, in C++ with Python bindings: Whitney stratifications, multiplicities, characteristic and Segre classes, and local invariants of algebraic varieties and maps.**

Helmer began as a reimplementation of Martin Helmer's Macaulay2 package
[`WhitneyStratifications`](http://martin-helmer.com/Software/WhitStrat/WhitneyStratifications.m2)
(version 2.23, June 2025), and is named in his memory; it now also computes Segre and
characteristic classes, Euler obstructions, local invariants of singularities, and polar,
ED and ML degrees. It needs no Macaulay2: Gröbner bases
come from [msolve](https://msolve.lip6.fr)'s F4 library, polynomial arithmetic and
factorisation from [FLINT](https://flintlib.org), and everything Macaulay2's
top-level packages used to provide (dimension, elimination, saturation, minimal
primes, conormal varieties, …) is implemented here. On the benchmarks of Helmer and
Mohr it is 38× to 5000× faster than the Macaulay2 package, with the same strata.

```python
import helmer

R  = helmer.Ring("x, y, z")
X  = helmer.Ideal(R, ["y^2*z - x^2"])        # Whitney umbrella
WS = helmer.whitney_stratify(X)
# {0: [ideal(z, y, x)], 1: [ideal(y, x)], 2: [ideal(y^2*z - x^2)]}
```

`WS[i]` lists the closures of the `i`-dimensional strata as prime ideals over ℚ; the
open strata are the connected components of `V(P)` minus the lower-dimensional
closures, exactly as in the Macaulay2 package. Over ℝ the same polynomials describe a
valid stratification (some strata may be empty or drop dimension), see [HLN].

The same from the command line, and from C++:

```
$ helmer "y^2*z - x^2"
Whitney stratification in C^3 with coordinates x, y, z (0.00 s)
  dim 2:  y^2*z - x^2
  dim 1:  y, x
  dim 0:  z, y, x
$ helmer --projective "x*y*z + x*y*w + x*z*w + y*z*w" --vars x,y,z,w     # the Cayley cubic: four nodes
```

```cpp
auto R = helmer::Ring::make({"x", "y", "z"});
helmer::Ideal X(R, {helmer::Poly(R, "y^2*z - x^2")});
helmer::Stratification S = helmer::whitney_stratify(X);   // S.strata[d]: prime ideals
```

## Install

```
pip install helmer-strat
```

Binary wheels for Linux (x86-64) and macOS 15 or later (Apple silicon and Intel), CPython 3.9–3.13, bundle
everything Helmer needs (GMP, MPFR, FLINT, msolve). The package is imported as `helmer` and installs the
`helmer` command.

Elsewhere (Windows, Linux on ARM), or to build from a clone of this repository, you need FLINT ≥ 3.0 with
GMP, msolve ≥ 0.6 (its `libneogb` library), a C++20 compiler and CMake ≥ 3.18. On Ubuntu 24.04:

```
sudo apt install libflint-dev libmsolve-dev cmake g++
pip install .                         # in a clone; or pip install helmer-strat --no-binary helmer-strat
```

On other systems, install FLINT from your package manager and build msolve from
[its source](https://github.com/algebraic-solving/msolve); `tools/build_wheel_deps.sh` does both.

## Getting started

[`examples/`](examples) has eleven short Python scripts, each runnable as it is and commented as a
tutorial, and a C++ program. Start with 01; after that each stands on its own.

| | shows |
|---|---|
| [01_first_stratification.py](examples/01_first_stratification.py) | rings, ideals, reading a stratification; curves, surfaces, several equations, projective varieties |
| [02_maps.py](examples/02_maps.py) | `map_stratify`: the roots of a x² + b x + c as (a, b, c) varies; where a map is not proper |
| [03_algebra.py](examples/03_algebra.py) | Gröbner bases, dimension, minimal primes, elimination, saturation, conormal varieties |
| [04_certified.py](examples/04_certified.py) | certified elimination: polynomial identities that prove where the critical values of a function lie |
| [05_linkages.py](examples/05_linkages.py) | singular configurations of four-bar linkages; free translation directions |
| [06_conormal_or_polar.py](examples/06_conormal_or_polar.py) | the two algorithms, side by side |
| [07_local_invariants.py](examples/07_local_invariants.py) | multiplicities, containment in the singular locus, polar sequences, Euler obstructions; minimal stratifications |
| [08_characteristic_classes.py](examples/08_characteristic_classes.py) | CSM classes and Euler characteristics by two routes; Chern–Mather classes per stratum; Segre, Chern–Fulton and Milnor classes |
| [09_constructible_functions.py](examples/09_constructible_functions.py) | indicators, Euler integrals, Euler-obstruction functions, pushforward along a map, nearby cycles |
| [10_singularities.py](examples/10_singularities.py) | Milnor and Tjurina numbers at a point, Lê numbers, Milnor fibres, μ* |
| [11_optimisation_and_statistics.py](examples/11_optimisation_and_statistics.py) | ED degrees (circle, ellipse, Eckart–Young), polar degrees, dual varieties, ML degrees |
| [cpp/stratify.cpp](examples/cpp/stratify.cpp) | the C++ API (`cmake -DHELMER_EXAMPLES=ON`) |

The functions are documented in [docs/API.md](docs/API.md).

## What is implemented

| Macaulay2 (`WhitneyStratifications`)   | Helmer                                   | Notes |
|---|---|---|
| `whitneyStratify(I, AssocPrimes=>false)` | `whitney_stratify(I, projective=False)` | Conormal algorithm of [HN] in the associated-prime-free form of [HM]. |
| `mapStratify(F, X, Y, AssocPrimes=>false, isProper=>…)` | `map_stratify(F, X, Y, proper=True)` | Stratifies source and target so Thom's isotopy lemma applies. |
| `nonProperSet(F, X, Y)` | `non_proper_set(F, X, Y)` | Jelonek set, via the closure of the graph in ℙⁿ × kᵐ. |
| `whitneyStratifyPol(I)` | `whitney_stratify(I, method="polar")` | Polar-variety route: randomised, non-minimal output. |
| `polarVars(I)` | `polar_varieties(I)` | |
| | `whitney_filtration(I)` | The closed dimension filtration, deferring prime decomposition; see below. |
| `minCoarsenWS(V)` | `min_coarsen(S)`, or `whitney_stratify(I, minimal=True)` | The minimal Whitney stratification; see below. |
| `polarSequence(X, Z)` | `polar_sequence(X, Z)`, `polar_multiplicity(X, Z, w)` | |
| `multiplicity(X, Y)` (`SegreClasses`) | `multiplicity(X, Y)` | Computed locally, without Segre classes. |
| `containedInSingularLocus(X, Y)` (`SegreClasses`) | `in_singular_locus(X, Y)` | |
| `eulerObsMatrix(V)` | `euler_obstruction_matrix(S)`, `euler_obstruction(X, Z)` | |
| `multCC(V)` | `cc_multiplicities(S)` | Same sign convention. |
| `CSM(I)`, `Euler(I)` (`CharacteristicClasses`) | `csm_class(I)`, `euler_characteristic(I)` | Also affine, and per stratum: `chern_classes(S)`. Hypersurfaces by Aluffi's formula. |
| `segre(X, Y)`, `projectiveDegrees(X, Y)` (`SegreClasses`) | `segre_class(X, Y)`, `projective_degrees(X, Y)` | In ℙᴺ; see below. |
| `Chern(I)` (`CharacteristicClasses`) | `chern_fulton_class(X)` | Chern–Fulton class. |
| | `milnor_class(X)` | c_F − c_SM, up to sign. |
| `dualVariety` (`Resultants`, degree only) | `dual_variety_degree(X)`, `projective_polar_degrees(X)` | Dimension, degree and dual defect; see below. |
| | `ed_degree(Z)`, `generic_ed_degree(X)`, `ml_degree(X)` | Euclidean distance and maximum likelihood degrees. |
| | `chern_classes(S)` | χ, CSM class, Chern–Mather class and CC multiplicity of every stratum. |
| | `le_numbers(f, X)`, `milnor_fibre_euler_characteristic(f, X)`, `sectional_milnor_numbers(f, X)` | Lê numbers, Milnor fibres, μ*; see below. |
| | `nearby_cycles(f, R)`, `vanishing_cycles(f, R)` | ψ_f(1), φ_f(1) as constructible functions. |
| | `ConstructibleFunction`, `indicator`, `.push`, `.pull`, `.integral` | Constructible functions and Euler calculus; see below. |
| | `critical_values(F, P, Y)`, `image_closure(F, X, Y)` | |
| | `global_polar_degrees(Z)`, `global_euler_obstruction(Z)` | Affine polar invariants (Seade–Tibăr–Verjovsky). |
| | `contained(X, Y)` | V(X) ⊆ V(Y); for ideals, `X.contains(Y)`. |
| `conormal(I)` | `conormal(I)` | In kⁿ × ℙⁿ⁻¹, variables `v_0..v_{n-1}`. |
| `decompose(I)` | `minimal_primes(I)` | New implementation; see below. |
| `eliminate`, `saturate`, `intersect`, `gb`, `dim`, `codim`, `independentSets` | same names / `Ideal` methods | |

Not yet ported: `mapStratifyPol`; Segre classes in products of projective spaces.
`AssocPrimes=>true` (the original [HN] route
via associated primes) is deliberately not ported: [HM] shows it is slower, and minimality
is better obtained by minimisation.

## How it works

* **Gröbner bases over ℚ.** msolve's F4 modulo 31-bit primes, Chinese remaindering
  and rational reconstruction; a reconstruction is accepted only after a
  fresh prime confirms it and every input generator reduces to zero over ℚ.
  Each call samples distinct random primes and groups results by leading monomials. Only two monomial orders are ever
  needed (DRL, and a two-block elimination order), both native to msolve.
* **Minimal primes.** Factorisation splitting, then a GTZ-style reduction: for a
  maximal independent set *u*, a block basis gives `h` with
  `V(I) = V(I : h^∞) ∪ V(I + h)`; the first part is the contraction of a
  zero-dimensional ideal over k(u), whose primes come from factoring the minimal
  polynomial of a linear form (FLINT multivariate factorisation over ℚ). Each candidate
  is **certified prime** by checking `dim_{k(u)} k(u)[x∖u]/P = deg μᵢ`; if a candidate
  fails, the ideal is made radical (Seidenberg) and/or the linear form is re-drawn.
* **Conormal varieties: hyperplane charts.** For a prime `I`, the conormal
  computation first looks for an affine linear form ℓ vanishing on every component of
  the singular locus but not on `V(I)`. On the dense open set ℓ ≠ 0, `V(I)` is smooth
  and the conormal equations `I + K` (K the (c+1)-minors of the Jacobian bordered by the
  dual coordinates) already define the conormal bundle, so `I(Con X) = (I + K) : ℓ^∞`.
  Helmer computes that saturation in one Gröbner basis: in coordinates where ℓ is a
  variable, homogenise and use graded reverse lexicographic order with ℓ last
  (Bayer's trick). It prefers a coordinate (in reverse input order), then a sparse
  linear form; `saturation="minor"` skips the chart.
* **Conormal varieties: one minor.** When no chart exists (the singular locus spans
  the affine hull), Helmer saturates by a *single* sparse *c*-minor `g ∉ I` instead of
  the whole minor ideal. Over the dense open set `g ≠ 0` the conormal is smooth and
  reduced, so `(I + K) : g^∞` is exactly `I(Con X)`. Saturations use the squarefree part
  of `g`. Charts and single minors are deterministic, and are the main reason for the
  speed-up on larger examples.
* **Reduced varieties.** `whitney_stratify` stratifies the reduced variety even when
  its input ideal is not radical: it uses the minimal primes for the component strata
  and their intersection for the singular locus of an equidimensional union.
* **Free directions.** On affine inputs Helmer first looks for constant directions v
  with ∂_v f = 0 for every generator f, so that `V(I)` is a product with an affine
  space (equations in the differences of joint coordinates of a mechanism, say). It
  stratifies a complementary linear slice, pulls the strata back and adds the number of
  free directions to their dimensions.

### What is probabilistic

Stratification has one Monte-Carlo step, the modular lift of Gröbner bases over ℚ (as in msolve
itself and Macaulay2's modular methods): a wrong answer requires a reconstruction that
is confirmed by a fresh 31-bit prime and passes the generator-reduction check.
The latter establishes that the reconstructed ideal contains the input ideal. The prime certificate in
`minimal_primes` and the conormal saturation are exact. Ideal membership and
elimination can be certified (next section); verifying every lifted Gröbner basis over
ℚ, which would certify a whole stratification, is not implemented yet.
Multiplicities, polar sequences and minimisation (next section) are Monte Carlo by
nature, being values at a *general* point; each is repeated with independent primes and
random choices until two runs agree.

## Filtrations without prime decomposition

`whitney_filtration(I)` returns the Whitney stratification as its closed dimension
filtration, `{d: J_d}` with V(J_d) the union of the stratum closures of dimension ≤ d,
and avoids prime decomposition wherever it can. Mechanisms are where this matters:
their configuration spaces are often reduced complete intersections whose prime
decomposition is the expensive step.

* **Reduced complete intersections stay whole.** If the number of equations equals the
  height, V(I) is a complete intersection, hence unmixed (S1); if moreover the Jacobian
  locus has smaller dimension, it is generically smooth on every component (R0), so I is
  reduced by Serre's criterion. Such an I is processed as one piece.
* **Finite loci are made reduced without decomposing.** Adding the squarefree part of
  each coordinate's eliminant gives the radical of a zero-dimensional ideal
  (Seidenberg's lemma).
* **Symmetries bound Whitney failures along curves.** For a lower curve Z, Helmer finds
  the affine-linear vector fields D with D(I_X) ⊆ I_X and D(I_Z) ⊆ I_Z. Their flows
  preserve the pair, so Whitney regularity at a general point of Z holds along every orbit
  on which some D is nonzero: if the common zeros of the fields on Z are finite, they are
  the only candidate failures, and no conormal variety is needed. (A family whose singular
  axis carries a ℂ*-action, like a weighted-homogeneous family with a shifted parameter,
  is the typical case.)

Elsewhere it falls back to the prime-by-prime route; `defer=False` uses it throughout.
The filtration is a valid Whitney filtration but need not be minimal, and it carries no
prime decomposition, so `min_coarsen` (which needs prime closures) does not apply to it
directly. On the test inputs every stratum of the minimal Whitney stratification lies in
the filtration (`tests/test_filtration.py`). The gain is largest where prime decomposition
was the bottleneck: the pinned five-bar and the rotating four-bar go from over two minutes
to milliseconds, and so does a Briançon–Speder-type quartic family with a shifted parameter
(eager route over two minutes; polar route then `min_coarsen`, 14 s; filtration, 4 ms, equal
to the minimal stratification).

## Multiplicities and minimal stratifications

`multiplicity(X, Y)` is the Samuel multiplicity of V(Y) along the irreducible V(X), which
equals the multiplicity of Y at a general point x of X. Helmer computes it at one such
point, over F_p for a random 31-bit prime p:

* **A general point.** Slice X by dim X random affine hyperplanes, take an F_p-root of
  the eliminant in one slice coordinate (FLINT), and solve for the others. Strata of
  conjugate points (an irreducible zero-dimensional prime of degree > 1) have F_p-points
  only for some primes; those primes are skipped.
* **A curve germ.** Cut Y by w − 1 general hyperplanes through x (w = dim_x Y), which keeps
  the multiplicity at x, and saturate by one more linear form through x. That removes any
  embedded component at x, so what is left near x is a Cohen–Macaulay curve, whose
  multiplicity is the length at x of its section by a further general hyperplane through
  x. Non-Cohen–Macaulay Y are therefore fine: for two planes meeting in a point of ℂ⁴ the
  answer is 2, where the length of a general linear section through the point is 3.

Every system solved has length at most deg Y. Macaulay2's `SegreClasses` instead counts
d^(dim Y − dim X) · deg Y points globally (d the degree of the equations of X) and
subtracts.

`polar_sequence(X, Z)` lists the multiplicities at a general point of X of the generic
polar varieties of Z, by dimension, ending with e_X(Z). Each is computed the same way, on
the slice: the polar locus is cut by the maximal minors of a random matrix bordered by
combinations of the Jacobian rows, saturated by one combination of c-minors (which turns the minor
equations into Lagrange-type equations, much cheaper for F4 than any low-degree equation
of the singular locus). Entries of dimension at most dim X vanish and are not computed: the
polar variety is too small to contain X, or equals the closure of a subset of Z_reg; so do
all entries below the top when e_X(Z) = 1.

`min_coarsen(S)` (and `whitney_stratify(I, minimal=True)`) returns the coarsest Whitney
stratification refined by S, using Teissier's criterion. Strata are processed from the
top down. A stratum X merges into the open stratum of Y when Y is the unique smallest
remaining stratum whose closure contains X, every remaining stratum whose closure contains
X also contains Y, Y-bar is smooth along X (e_X(Y-bar) = 1), and every larger such stratum
Z has the same polar multiplicities along X as along Y. Polar sequences are compared entry
by entry and the comparison stops at the first difference. On the benchmarks coarsening
costs about as much as stratifying: 0.07 s for [HM] Example 1.1 (10 strata to 7), 0.2 s
for X₂ (4 to 3), 0.9 s for `briancon_speder_small` and 19 s for Briançon–Speder, which
keeps its origin: there the polar curve of the hypersurface has multiplicity 2 against 0
along the t-axis, and the polar surface 32 against 30.

## Euler obstructions, characteristic cycles and Chern classes

`chern_classes(S)` takes a Whitney stratification and returns, for every stratum, the
Euler characteristic of the open stratum, its Chern–Schwartz–MacPherson class, the
Chern–Mather class of its closure and its characteristic-cycle multiplicity;
`euler_characteristic(I)` and `csm_class(I)` add these up for V(I). Classes are lists
[a_0, …, a_N], a_k the degree of the k-dimensional part in A_*(ℙ^N) (Macaulay2's `CSM` is
Σ a_k H^(N−k)); an affine variety is taken in 𝔸^N ⊂ ℙ^N. Three ingredients, none of them
Segre classes:

* **Local Euler obstructions** from the polar sequences above (Lê–Teissier:
  Eu = Σ (−1)^(d−j) m_j), giving the unitriangular matrix Eu_{T̄}(S) over pairs of strata, as
  M2's `eulerObsMatrix`. Characteristic-cycle multiplicities solve
  Σ_T (−1)^(dim X − dim T) m_T Eu_{T̄} = 1, as M2's `multCC`.
* **Global Euler obstructions.** For an affine variety Z of dimension d, Seade–Tibăr–Verjovsky
  give Σ_S χ(S) Eu_Z(S) = Σ_i (−1)^(d−i) γ_i, where γ_i is the degree of the i-dimensional
  global polar variety: a count of points of the polar locus on a general affine-linear
  space of codimension i, off the singular locus (same Lagrange-type saturation as above).
  Since the matrix is unitriangular, the global Euler obstructions of the stratum closures
  give the Euler characteristics of all strata (Schürmann–Tibăr).
* **Classes from sections.** The same on general linear sections gives χ(S ∩ L_r) for all
  r; for projective input on the pieces L_r ∖ L_{r+1} of a general flag, each an affine
  space. By Schürmann's transversality theorem, c_*(φ·1_L) = c(N_L)^(−1) ∩ c_*(φ)·[L], so
  χ(S ∩ L_r) = Σ_{k≥r} a_k C(−r, k−r), a triangular system for the CSM class; with Eu
  in place of 1, for the Chern–Mather class.

Macaulay2's `CharacteristicClasses` computes CSM classes of projective varieties from
projective degrees of polar maps, with inclusion–exclusion over the generators; here
there is no inclusion–exclusion, affine varieties are allowed, and every stratum gets its
own classes. On the projective fixtures, χ(X̄) = χ(X ∩ chart) + χ(X̄ ∩ hyperplane) with the
two sides computed independently (affine and projective code), and the values are checked
against closed forms: smooth hypersurfaces, singular plane cubics, the Cayley cubic
(9 − 4 nodes), cones over plane curves (CC multiplicity (d−1)², the Milnor number, at the
vertex). `bench/m2_characteristic_checks.m2` and `bench/characteristic_compare.py` print
Macaulay2's and Helmer's values for the same inputs.

The characteristic cycle sees topology, not Whitney's conditions. Strata that
`min_coarsen` removes get multiplicity 0 (the three curves of [HM] Example 1.1, the origin of
X₂), and so does the origin of Briançon–Speder, which is a genuine Whitney stratum: the
family is μ-constant there, hence topologically trivial along the t-axis. Its 35 points
where μ jumps have multiplicity 1, and χ = 1 for the whole hypersurface. Timings:
Briançon–Speder 20 s (after 46 s of stratification and coarsening), the small version 0.7 s,
every fixture together 1 s.

## Constructible functions and Euler calculus

A `ConstructibleFunction` on affine space is a ℤ-linear combination Σ c_V 1_V of indicator
functions of irreducible closed subvarieties (prime ideals). These are a free basis, so the
representation is canonical and functions coming from different stratifications add without
a common refinement.

```python
from helmer import Ring, Ideal, indicator
C, W = Ring("a,b,c,d"), Ring("x,y")
arm = indicator(Ideal(C, ["a^2+b^2-1", "c^2+d^2-1"]))   # planar arm, unit links
arm.push(["a+c", "b+d"], W)       # configurations over each end-effector position
# +2·1[ideal()] -1·1[ideal(x^2 + y^2 - 4)] -2·1[ideal(x^2 + y^2)]
```

`indicator(I)` (by inclusion–exclusion over the minimal primes), `from_strata(S, values)` and
`euler_obstruction_function(V)` build functions; `+`, `−`, scalar and pointwise `*` combine
them; `.value(X)` evaluates at a general point of V(X), `.on(S)` on the strata of a
stratification, `.integral()` is the Euler integral Σ c_V χ(V), `.pull(F, X)` is f*, and
`.eu_decomposition()` and `.characteristic_cycle()` express φ in the basis of Euler obstructions
Eu_W and as Σ m_W [T*_W] (the conormal of W with multiplicity (−1)^dim W times its
Eu-coefficient).

`.push(F, T)` is f_*: (f_*φ)(y) = ∫ φ over f⁻¹(y). The value over a target stratum T is the Euler
characteristic of the preimage of deg T general points of T (a variety over ℚ), divided by
deg T, so what matters is a target stratification over which fibres are topologically
constant:

* **Maps to a line.** The candidates are the critical values of f on the strata of V and the
  Jelonek set, which for a map to a line is finite (f is then proper over its complement)
  or the whole line. In the latter case, as for Broughton's polynomial x(xy − 1), which has
  no critical points but an atypical fibre over 0, Helmer also takes the critical values of
  the projection on the strata of (closure of the graph in ℙⁿ × ℂ) ∪ (hyperplane at
  infinity × ℂ), chart by chart. That is a superset of the bifurcation values: the minimal
  Whitney stratification of the union is global and contains the boundary as a union of
  strata, and refining only adds critical values. The charts at infinity can be expensive:
  a family of hypersurfaces whose closure is badly singular at infinity (Briançon–Speder,
  projected to its parameter) is out of reach for now.
* **Other targets.** `map_stratify(..., proper=False)`, whose Jelonek flag makes each
  restriction proper over the target strata (Thom). If some map in the flag is non-proper
  over a dense part of a positive-dimensional image, the flag says nothing there, and `push`
  raises `NotImplementedError` rather than return a function that may be wrong.

Euler characteristics come from `chern_classes`, so this is Monte Carlo in the same sense;
values over general points are computed twice, with independent random choices, and must
agree. The tests check closed forms: finite maps, Broughton's polynomial, the family
y² = x³ + t (χ −1 generically, 1 over the cusp), the number of roots of ax² + bx + c, and the
arm above (2 configurations, 1 on the reach circle, a circle over the origin and none over the
rest of the isotropic cone); pushforward preserves Euler integrals.

## Lê numbers, Milnor fibres and nearby cycles

For a polynomial f on affine space, `le_numbers(f, X)` returns Massey's Lê numbers
λ⁰, …, λˢ of f at a general point p of V(X) ⊆ V(f) (s the dimension of the critical locus
Σf there); for an isolated singularity this is [μ]. In generic linear coordinates z
centred at p (directional derivatives along random vectors), with Γ^k the closure of
V(∂_k f, …, ∂_n f) minus Σf and Γ^(k+1)·V(∂_k f) = Γ^k + Λ^k,

  λ^k = (Λ^k · V(z_0, …, z_(k−1)))_p = i_p(Γ^(k+1) ∩ H_k, V(∂_k f)) − e_p(Γ^k).

Both terms are computed like the local invariants above: the first is a length at p on the
curve germ Γ^(k+1) ∩ H_k inside the slice H_k = V(z_0, …, z_(k−1)) (Σf removed by saturating
with a combination of the other partials, which vanishes on Σf only), the second is a
multiplicity. `milnor_fibre_euler_characteristic` is 1 + Σ (−1)^(n−k) λ^k, and
`sectional_milnor_numbers` is Teissier's μ* (Milnor numbers on general planes through p).

`nearby_cycles(f, R)` is ψ_f(1), χ of the Milnor fibre at each point of V(f), as a
`ConstructibleFunction`: any Whitney stratification of V(f) satisfies Thom's a_f
condition (Briançon–Maisonobe–Merle), so it is constant on strata. `vanishing_cycles` is
φ_f(1) = ψ_f(1) − 1_{V(f)}, and its `.characteristic_cycle()` gives CC(φ_f).

Checks that do not share code with these formulas:

* For weighted-homogeneous f the Milnor fibre at the origin is the global fibre f⁻¹(1); its
  Euler characteristic, from `chern_classes`, agrees on seven isolated and non-isolated
  examples (xyz: λ = (2, 3), χ = 0; x²y² + y²z² + z²x²: λ = (18, 3), χ = 16; …).
* Briançon–Speder: μ* = (364, 26, 4) for t ≠ 0 and (364, 28, 4) at t = 0, as Kouchnirenko's
  formula gives on a general plane; meanwhile the family's Lê numbers along the t-axis and at
  the origin agree (μ-constant: topologically trivial, not Whitney).
* CC(φ_xyz), computed from Euler obstructions and global polar degrees, has multiplicity 1 on
  each axis and 2 at the origin: the Lê cycles, as Massey's theory says.

## Milnor and Tjurina numbers at a point

`milnor_number(f, point)` and `tjurina_number(f, point)` give μ = dim O_a/(∂f) and
τ = dim O_a/(f − f(a), ∂f) at a rational point a (default the origin). After translating a to the
origin, the local length of an ideal I is found by doubling N in
L_N = dim O/(I + (z₁ᴺ, …, z_sᴺ)): the sequence is non-decreasing, and L_N = L_2N forces (zᴺ) ⊂ I
locally by Nakayama's lemma, so L_N is the local length and the point is certified isolated.
Each step is one msolve computation with s extra generators, so no global critical locus and no
local standard basis is needed. A non-isolated critical point raises ValueError.

Against Singular's `milnor` and `tjurina` (local standard bases over ℚ), the two are level on
easy germs: 1–7 ms here for both numbers with two agreeing primes, e.g. μ = 3884, τ = 2912 for
x⁸ + y⁹ + z¹⁰ + w¹¹ + x²y²z²w². On germs with many higher-order terms, Singular did not finish
within 300 s on cases this route answers in seconds.

## Segre classes, Chern–Fulton and Milnor classes

`segre_class(X, Y)` is the Segre class s(X ∩ Y, Y) of homogeneous ideals in ℙᴺ (Y defaults
to ℙᴺ), pushed forward to A_*(ℙᴺ) and returned as the degrees [s_0, …, s_N] of its
dimension-k parts, the convention of `csm_class`. With m = dim Y and d the largest degree of
X's generators, the degree-d part of X defines a rational map Y ⇢ ℙʳ with base scheme X ∩ Y.
Its projective degrees (`projective_degrees`)

  g_i = #( Y ∩ (i general hyperplanes) ∩ (m − i general elements of X_d) ) off V(X)

are lengths of zero-dimensional schemes in a general affine chart, saturated by one general
element of X; each is computed modulo random primes like the local invariants. On the blow-up
of Y along X, with h the hyperplane class, E the exceptional divisor and ℓ = dh − E,
g_i = ∫ h^i ℓ^(m−i), and Fulton's formula s(X, Y) = Σ_{j≥1} (−1)^(j−1) π_*(E^j) gives

  deg s_k = (−1)^(j−1) Σ_{t=0}^{j} C(j, t) d^(j−t) (−1)^t g_(m−t),   j = m − k,

as in Aluffi and Harris–Helmer. Top-dimensional components of Y lying in X add their degree to
s_m (Fulton, Lemma 4.2). The top-dimensional part of s(X, Y) is Σ e_(X_i)(Y) deg X_i, which the
tests compare with `multiplicity`.

Consequences:

* `chern_fulton_class(X)` = c(Tℙᴺ) ∩ s(X, ℙᴺ). For smooth X it equals the CSM class: for
  ℙ² × ℙ² ⊂ ℙ⁸ both give [9, 18, 24, 18, 6, 0, …], in 0.02 s by Segre classes and 21 s from a
  stratification.
* `hypersurface_csm_class(f)` is Aluffi's formula c_SM(X) = c(Tℙᴺ) ∩ (s(X, ℙᴺ) + c(L)⁻¹ ∩
  (s(Y, ℙᴺ)^∨ ⊗ L)), L = O(deg f), Y the singular subscheme V(∂f). It needs one Segre class
  and no stratification. For an affine hypersurface, `affine_hypersurface_csm_class(f)` applies
  it to the closure and subtracts the part at infinity, V(top-degree form) ⊂ ℙ^(n−1).
  `csm_class` uses these for every hypersurface, affine or projective: the 3×3 determinantal
  cubic in ℙ⁸ takes 0.01 s against 27 s from a stratification, and the Briançon–Speder
  hypersurface in 𝔸⁴ 0.7 s against 125 s, with the same answers. `csm_class(...,
  method="segre")` extends this to any V(I) by inclusion–exclusion over the generators
  (2^r − 1 hypersurfaces); `method="strata"` forces the stratification.
* `milnor_class(X)` = (−1)^(dim X) (c_F(X) − c_SM(X)) (the sign of Brasselet–Lehmann–Seade–Suwa),
  supported on the singular locus. For a hypersurface with isolated singularities it is
  Σ_p μ_p [p]; the tests check nodes, cusps, three lines and y³z = x⁴ (μ = 6).

Closed forms checked: points, divisors (dH/(1 + dH)), complete intersections, smooth curves
([X] − c_1(N)), and Macaulay2's documented example (three concurrent coordinate lines in ℙ³:
s = −10[pt] + 3[line], the same as the twisted cubic, of which it is a flat limit). The
Aluffi CSM classes agree with the stratification route on every hypersurface tested.

## Polar degrees, dual varieties, ED and ML degrees

These are counts of critical points on the regular locus: lengths of zero-dimensional schemes
modulo random primes, with the singular locus removed by saturating with h = det(JR · R2)
(JR random combinations of Jacobian rows), never by computing it. ED and ML degrees use
Lagrange multipliers (grad = Σ λ_k JR_k, in n + codim variables), which keeps the equations at
the degrees of the input.

* `projective_polar_degrees(X)`: δ_i, the degree of the i-dimensional polar variety of the
  projective variety V(X), i = 0..dim X. These are the global polar degrees of a general
  affine chart, because projecting from a general centre at infinity is a general linear
  projection of the chart. δ_(dim X) = deg X. Global polar varieties are cut out in kernel
  coordinates: rank (JR · B) < c iff μ · JR · B = 0 for some μ ∈ ℙ^(c−1) (B a general basis of
  the projection's kernel), which gives n − i − 1 equations of degree deg F in place of
  C(n − i − 1, c) minors of degree c(deg F − 1). The projection to x is birational onto the
  polar variety, so degrees are unchanged; P² × P³ ⊂ ℙ¹¹ takes 11 s instead of 126 s, and
  G(2, 5) 0.08 s instead of 0.94 s. (Local polar multiplicities keep the minors: at a singular
  point the incidence variety can have a positive-dimensional fibre, so its multiplicity is
  not the polar variety's.)
* `dual_variety_degree(X)`: (dimension, degree) of the projective dual. If k is the least index
  with δ_k ≠ 0, the dual has dimension N − 1 − k and degree δ_k (Holme, Piene); k is the dual
  defect. The dual of ℙᴺ is empty, returned as (−1, 0).
* `generic_ed_degree(X)` = Σ δ_i, the ED degree after a general change of coordinates
  (Draisma–Horobeţ–Ottaviani–Sturmfels–Thomas, Theorem 5.4).
* `ed_degree(Z)`: the critical points of Σ (x_i − u_i)² on V(Z)_reg for general u, in the given
  coordinates. A homogeneous Z gives the ED degree of the cone, which is the projective ED
  degree. The circle has ED degree 2, the ellipse 4, and 3×3 matrices of rank ≤ 2 have 3
  (Eckart–Young).
* `ml_degree(X)`: the critical points of Σ u_i log x_i on V(X) ∩ {Σ x_i = 1}, off the
  coordinate hyperplanes, for general u (Catanese–Hoşten–Khetan–Sturmfels). The independence
  model has ML degree 1, 3×3 matrices of rank ≤ 2 have 10, and 4×4 matrices of rank ≤ 3 have
191 (15 s for two agreeing runs; the same Lagrange system with one saturation takes 46 s in
Macaulay2 1.22).

Both degrees have a second route, `method="euler"`, through Euler obstructions and
constructible functions: EDdeg(Z) = (−1)^dim Z ∫ Eu_Z over the complement of the isotropic
quadric Σ (x_i − u_i)² = 0 (Maxim–Rodriguez–Wang), and MLdeg(X) = (−1)^dim X ∫ Eu_X over the very
affine part (Budur–Wang, Rodriguez–Wang). It needs a Whitney stratification and a prime input,
and the tests check that the two routes agree on smooth and singular curves and surfaces
(including Cayley's four-nodal cubic).

Checks: a general plane curve of degree d has class d(d − 1), ED degree d² and, by Huh's
theorem (ML degree = signed χ of the very affine curve, here 3d − d² − 4d), ML degree d² + d.
Singular cubics have dual degrees 4 (nodal) and 3 (cuspidal), and the twisted cubic has polar
degrees (4, 3).

## Certified membership and elimination

`certify_membership(I, h, block)` returns cofactors with h = Σ c_j g_j over the
generators g_j of I, and `eliminate_certified(I, vars)` returns `eliminate(I, vars)`
together with such a certificate in I for each generator. A certificate is *found*
heuristically: the cofactors' coefficients are the unknowns of a linear system over a
bounded support (degree ≤ D_A in the `block` variables, ≤ D_B in the others, for a
small range of bounds ordered by system size). One elimination modulo a ~26-bit prime
picks a nonsingular square subsystem (pivot columns and independent rows), which is
solved by p-adic lifting from a single LU factorisation, with rational reconstruction
attempted as the precision grows. It is *returned* only after the
identity has been checked exactly in FLINT's `fmpq_mpoly`, so it proves membership
whatever the reliability of the modular steps or of the Gröbner basis; `None` proves
nothing. `verify_membership(I, h, cofactors)` repeats the exact check against the
generators of the ideal I (a list of generators and a ring also works).
`max_unknowns` (default 4,000) caps the linear systems tried: the first elimination is
dense, so memory grows like rows × unknowns and time like unknowns³.

For an elimination generator P this proves P ∈ I, hence P vanishes on V(I) over ℂ,
which is the direction needed to bound critical values: with
I = (∂f/∂x_1, …, ∂f/∂x_n, f − ε), every critical value of f is a root of the
certified P(ε), including when the critical points are not isolated. Only a nonzero
certified generator gives a bound; if the elimination ideal comes back zero, both
returned lists are empty.

```python
R = helmer.Ring("x, y, epsilon")
f = "(x^2+y^2-1)*(x^2+y^2-4)"            # critical points form a circle
I = helmer.Ideal(R, ["2*x*(2*x^2+2*y^2-5)", "2*y*(2*x^2+2*y^2-5)", f + "-epsilon"])
J, (cert,) = helmer.eliminate_certified(I, ["x", "y"])
# J = (epsilon^2 - 7/4*epsilon - 9): critical values 4 (origin) and -9/4 (a circle)
```

Measured on critical-value ideals (single equation f, or F = Σ f_i² for systems):
the certificates found have block degree deg f − 1 to deg f + 1 and degree
deg P − 1 in ε, so the linear systems stay small.

Timings of `eliminate_certified` (beyond `eliminate`), from `bench/certify_bench.py`;
"before" is the CRT version (a full dense elimination for every prime).

| input | deg P | unknowns | before (s) | after (s) |
|---|---|---|---|---|
| torus in ℝ³ (deg 4) | 3 | 240 | 0.07 | 0.02 |
| two spheres meeting in a circle (deg 4) | 3 | 240 | 0.08 | 0.02 |
| Clifford torus (F, deg 4, 4 variables) | 3 | 1,890 | 17.2 | 3.6 |
| 5 concentric circles (deg 10, critical circles) | 5 | 990 | 1.5 | 0.28 |
| 5 separated circles (deg 10) | 10 | 1,980 | 22.7 | 3.5 |
| 6 separated circles (deg 12) | 12 | 2,808 | 122.8 | 16.8 |
| 8 concentric circles (deg 16, critical circles) | 8 | 3,264 | 144.0 | 15.1 |

Almost all of the remaining time is the one dense elimination per bound tried
(including the bounds that turn out too small); the lifting itself takes 1–2 s on the
largest cases. A sparse first elimination, or skipping bounds that never succeed, is
the next step.

## Conormal or polar?

In Macaulay2 the polar route is far faster than the conormal route (X₁ below: 2.7 s vs
210 s), because M2 saturates the conormal ideal by the entire ideal of minors. Helmer
uses a hyperplane chart or one sparse minor (exact for prime input, see above), which removes
that bottleneck. As a result the conormal route is the default: on every benchmark so far it
is faster than the polar route, and it is deterministic.

| Example | M2 conormal | M2 polar | Helmer conormal | Helmer polar |
|---|---|---|---|---|
| [HM] X₁ | 210 s | 2.7 s | 0.04 s | 1.2 s |
| [HM] X₂ | 7.2 s | 208 s | 0.19 s | 16.0 s |
| [HM] Example 1.1 | 14.1 s | 22.0 s | 0.18 s | 8.6 s |

Helmer times measured 25 Nov 2026 (best of three, `set_seed(1)` for the polar route); Macaulay2
times as in the table below.

The polar route draws random linear projections, so it returns valid but generally
non-minimal stratifications with random extra strata (exactly as in M2). Neither
route is minimal in general: on Example 1.1 the conormal route returns three
non-minimal curves, and on X₂ both conormal and the associated-primes route return a
non-minimal point. The tests check every polar output against the *minimal*
stratification computed by M2's `minCoarsenWS`. `polar_bound` (default 1000) sets the
size of the random coefficients: smaller is faster but raises the small probability of
an unlucky projection.

The Briançon–Speder family `x⁵ + y⁷z + z¹⁵ + t·xy⁶` (μ-constant, but not Whitney
equisingular along the t-axis) uses the chart `z ≠ 0`. Helmer finds the point at the
origin where Whitney's condition fails, in 35 s; its degree-nine analogue
`briancon_speder_small` takes 0.3 s (`python bench/run_helmer.py briancon_speder`).

## Validation and speed

`tests/test_helmer.py` checks Helmer against Macaulay2 1.22 + WhitneyStratifications
2.23 (with `AssocPrimes=>false`) on the package's documentation examples, the
benchmark varieties of [HM], and assorted singular surfaces, curves and projective
hypersurfaces; plus both root-classification examples for `mapStratify` and a battery
of `decompose` comparisons. All agree: same strata, same dimensions. Polar outputs
are checked to refine the minimal stratification. Further tests cover nonreduced input,
the hyperplane charts against the single-minor saturation, free directions (against the
direct computation), and certified membership and elimination. `tests/test_local.py`
checks multiplicities and polar sequences against closed forms (cones over plane curves of
degree d: polar sequence (0, d(d−1), d), Euler obstruction 2d − d²), `min_coarsen` against
M2's `minCoarsenWS` where recorded, the polar route against the conormal route (the polar
route adds random extra strata; after coarsening the two agree on every affine example),
and projective varieties against their affine cones. `tests/test_filtration.py` checks that `whitney_filtration` contains the minimal stratification on every example, and `tests/test_characteristic.py` the Euler obstructions, Euler characteristics and Chern classes, `tests/test_constructible.py` the Euler calculus, and `tests/test_le_numbers.py` Lê numbers, nearby cycles and Milnor and Tjurina numbers, `tests/test_segre.py` Segre, Chern–Fulton, Milnor and CSM classes, and `tests/test_critical.py` polar degrees, duals and ED and ML degrees (284 tests, about 35 s).
Independently of the fixtures, on every example of `bench/examples.py` the chart
saturation agrees with the exact saturation by all minors, and adding a free variable
(with a random rational shear) shifts every stratum up by one dimension.

Wall-clock times on the same 2-core machine (M2 `cpuTime`; Helmer via Python, best of
three, 25 Nov 2026):

| Example | Macaulay2 | Helmer |
|---|---|---|
| Whitney cusp | 0.09 s | < 0.01 s |
| Projective quartic (`quartic_P`) | 0.39 s | 0.01 s |
| [HM] Example 1.1 (hypersurface in ℂ⁴) | 14.1 s | 0.18 s |
| [HM] X₁ (complete intersection in ℂ⁴) | 210 s | 0.04 s |
| [HM] X₂ | 7.2 s | 0.19 s |
| `mapStratify` Feynman example (package docs) | 1.38 s | 0.07 s |

## Differences from the Macaulay2 package

* Components of a non-equidimensional `X` are filed under their own dimension (the M2
  package files every component under `dim X`), and all pairs of components are
  intersected up front.
* In `mapStratify`, the M2 code pulls Whitney points of `Y` back to `X` with the
  *forward* elimination (`elimIm`), which is only correct for coordinate projections;
  Helmer uses the preimage `f⁻¹(K) ∩ X` throughout.
* `minCoarsenWS` (2.23) differs from Teissier's criterion as implemented here in three
  places, which can make it return a stratification that is not Whitney:
  (a) for affine input the test for Y-bar being singular along X computes the
  multiplicity of X along *itself*, which is always 1, so the test never fires;
  (b) the polar test loops over the strata Z containing X but reads them as `Zlist_b`
  instead of `Zlist_(contY_b)`, i.e. by position in the whole level, so it can compare
  strata that do not contain X and skip those that do (umbrella ∪ the plane x = 5 loses
  the umbrella's origin if the plane comes first);
  (c) a stratum contained in no stratum closure of the next nonempty level up is dropped
  unchecked (cone ∪ the plane z = 5 loses the cone's vertex). Both examples are tests.
* The Gröbner prime stream is seeded from system randomness. For reproducible
  runs, `helmer.set_seed` seeds both the prime stream and the separate stream
  for geometric choices.

## Building and testing

With the dependencies of [Install](#install) (for a build from source):

```
pip install .                      # the Python module and the helmer command
pytest tests/                      # 85 tests, about 20 s
sh examples/run_all.sh             # every example
cmake -S . -B build -DHELMER_PYTHON=OFF -DHELMER_EXAMPLES=ON && cmake --build build   # C++ library and example
```

## Citing

If Helmer helps your research, please cite the software with the version you used. The DOI
[10.5281/zenodo.24531434](https://doi.org/10.5281/zenodo.24531434) covers all versions and
resolves to the newest; each release also has its own DOI on Zenodo, linked from its
[release page](https://github.com/viditnanda/Helmer/releases). GitHub's "Cite this repository"
button gives the entry from `CITATION.cff`. Please also cite the papers behind the algorithms: [HN] for the conormal algorithm, [HM] for the form
implemented here and for the polar route, and [HLN] for stratifications of real
varieties and maps.

## Licence

GPL-3.0-or-later. msolve is GPL-2.0-or-later and FLINT LGPL-3.0-or-later, so any
distributed binary of Helmer is GPL regardless.

## References

* [HN] M. Helmer, V. Nanda. *Conormal spaces and Whitney stratifications.* Found. Comput. Math. (2022), with correction (2023); arXiv:2106.14555.
* [HLN] M. Helmer, A. Leykin, V. Nanda. *Effective Whitney stratification of real algebraic varieties.* Math. Comp. (2025); arXiv:2307.05427.
* [HM] M. Helmer, R. Mohr. *Faster computation of Whitney stratifications and their minimization.* arXiv:2406.17122.
* [HT] M. Helmer, F. Tellander. *Spectral decomposition of Euler–Mellin integrals.* arXiv:2505.12458.
* D. T. Lê, B. Teissier. *Variétés polaires locales et classes de Chern des variétés singulières.* Ann. of Math. 114 (1981).
* B. Teissier. *Variétés polaires II: multiplicités polaires, sections planes, et conditions de Whitney.* LNM 961 (1982).
* J. Seade, M. Tibăr, A. Verjovsky. *Global Euler obstruction and polar invariants.* arXiv:math/0310431.
* J. Schürmann, M. Tibăr. *Index formula for MacPherson cycles of affine algebraic varieties.* arXiv:math/0603338.
* D. B. Massey. *Lê Cycles and Hypersurface Singularities.* LNM 1615 (1995).
* J. Briançon, P. Maisonobe, M. Merle. *Localisation de systèmes différentiels, stratifications de Whitney et condition de Thom.* Invent. Math. 117 (1994).
* J. Schürmann. *Chern classes and transversality for singular spaces.* In *Singularities in Geometry, Topology, Foliations and Dynamics* (2017).
* W. Fulton. *Intersection Theory.* 2nd ed., Springer (1998).
* P. Aluffi. *Chern classes for singular hypersurfaces.* Trans. Amer. Math. Soc. 351 (1999).
* P. Aluffi. *Computing characteristic classes of projective schemes.* J. Symbolic Comput. 35 (2003).
* C. Harris. *Computing Segre classes in arbitrary projective varieties.* J. Symbolic Comput. 82 (2017).
* C. Harris, M. Helmer. *Segre class computation and practical applications.* Math. Comp. 89 (2020); arXiv:1806.07408.
* J.-P. Brasselet, D. Lehmann, J. Seade, T. Suwa. *Milnor classes of local complete intersections.* Trans. Amer. Math. Soc. 354 (2002).
* R. Piene. *Polar classes of singular varieties.* Ann. Sci. ÉNS 11 (1978).
* J. Draisma, E. Horobeţ, G. Ottaviani, B. Sturmfels, R. Thomas. *The Euclidean distance degree of an algebraic variety.* Found. Comput. Math. 16 (2016).
* F. Catanese, S. Hoşten, A. Khetan, B. Sturmfels. *The maximum likelihood degree.* Amer. J. Math. 128 (2006).
* J. Huh. *The maximum likelihood degree of a very affine variety.* Compos. Math. 149 (2013).
* L. Maxim, J. I. Rodriguez, B. Wang. *Euclidean distance degree of the multiview variety.* SIAM J. Appl. Algebra Geom. 4 (2020).
* J. I. Rodriguez, B. Wang. *Computing Euler obstruction functions using maximum likelihood degrees.* Int. Math. Res. Not. (2020).
* N. Budur, B. Wang. *Bounding the maximum likelihood degree.* Math. Res. Lett. 23 (2016).
* msolve: J. Berthomieu, C. Eder, M. Safey El Din. *msolve: a library for solving polynomial systems.* ISSAC 2021.
* FLINT: The FLINT team. *FLINT: Fast Library for Number Theory.*
