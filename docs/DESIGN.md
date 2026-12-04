# Helmer 3.0 design

Status: draft for discussion. Nothing here is implemented yet.

Helmer started as a port of Macaulay2's `WhitneyStratifications`. Since 1.0 it has grown local
multiplicities, minimal stratifications, Euler obstructions, CSM and Chern–Mather classes,
constructible functions, Lê numbers and nearby/vanishing cycles. It is now a library for the
intersection theory and singularity theory of complex algebraic varieties, and its interface should
say so. This document fixes what goes in and what comes out.

## Agreed decisions

1. **C++ computes, Python presents.** Every routine whose cost grows with the input (Gröbner bases,
   saturations, slicing, point counts, pushforwards, Möbius inversions over strata) lives in C++.
   Python is for object wrappers, printing, conversion and I/O only. A consequence:
   `ConstructibleFunction` and its pushforward, currently orchestrated in
   `python/helmer/constructible.py` with polynomials round-tripped through strings, moves to C++.
2. **Spaces own projectivity.** A variety knows whether it lives in affine or projective space. The
   `projective=` flag disappears from the new API.
3. **Coefficients are ℚ.** Number fields are deferred. Galois orbits (for example the 35
   Briançon–Speder points) stay as zero-dimensional primes over ℚ.
4. **The release is 3.0.** (2.0 shipped the functional API as it stood.) The functional API stays available, marked legacy, and is
   implemented on top of the new objects.

## Inputs

| Object | Meaning | Notes |
|---|---|---|
| `AffineSpace(n)`, `ProjectiveSpace(n)` | ambient space with its coordinate ring | products ℙ^a × ℙ^b later |
| `Variety(space, I)` | closed subvariety V(I) | components, dimension, degree, singular locus |
| `LocallyClosed(X, Z)` | X ∖ Z | strata, complements, Milnor fibres, constructible pieces |
| `Point` | a rational point, a Galois orbit, or `X.general_point` | every local invariant is evaluated at one of these |
| `Map(source, target, F)` | polynomial map; later rational maps with base locus | carries source and target |
| `Function(X, f)` | regular function on X | input to Milnor fibres, critical values, ψ_f, φ_f |

## Outputs

| Object | Contents |
|---|---|
| `Stratification` | strata as prime closures, closure poset, `.minimal()`, `.filtration()`, restriction; a lazily filled invariant table (multiplicity, polar sequence, Euler obstruction, CC multiplicity, χ, CSM, Milnor-fibre χ, Lê numbers) exportable as a dataframe or LaTeX |
| `ConstructibleFunction` | as now, extended to projective spaces |
| `Cycle` | Σ n_i [V_i]: intersection products, Lê cycles, characteristic cycles Σ m_S [T*_S] |
| `ChowClass` | class in A_*(ℙ^N) (later in products), with arithmetic and Macaulay2 H-convention printing |
| integers | local and global numbers, with provenance on the carrying object: exact, certified, or Monte Carlo with the number of agreeing runs |
| interop | export to Macaulay2, Sage and JSON; import ideals in Macaulay2 syntax |

## Out of scope

- Analytic germs and power-series input.
- General schemes, beyond the non-reduced Y that multiplicities e(X, Y) already accept.
- Real-specific outputs. These belong in Harpe, with Helmer supplying the complex skeleton.
- D-module computations (characteristic varieties, b-functions, multiplier ideals). They need
  Gröbner bases over the Weyl algebra, which msolve does not provide.
- Abstract intersection theory on Grassmannians and bundles (Macaulay2's `Schubert2`).

## Proposed additions: Macaulay2 functions within reach

Each item below needs at most one new C++ kernel built from primitives Helmer already has
(mod-p saturation, zero-dimensional length, random slicing, polar and Lê-number machinery).

### Already covered; needs only a name in the new API

| Macaulay2 | Helmer |
|---|---|
| `SegreClasses: multiplicity, isComponentContained, containedInSingularLocus` | `multiplicity`, `contained`, `in_singular_locus` |
| `CharacteristicClasses: CSM, Euler, EulerAffine` (in ℙ^n) | `csm_class`, `euler_characteristic` |
| `WhitneyStratifications` (all) | ported in 1.0 |

### The Segre-class kernel and its consequences

Items 1 and 3, CSM classes of hypersurfaces by Aluffi's formula, and the Milnor class are in
PR #22.

1. **`segre`, `segreDimX`, `projectiveDegrees` (SegreClasses).** s(X, Y) for X ⊂ Y ⊂ ℙ^n, by the
   Harris–Helmer projective-degree method. Each projective degree is the length of a
   zero-dimensional saturation, which is the existing mod-p `saturate` and `length`.
2. **`projectiveDegrees`, `degreeMap`, `isBirational`, `isDominant` (Cremona).** The projective
   degrees of a rational map are the same computation with the base locus in the role of X.
3. **`Chern` (CharacteristicClasses).** The Chern–Fulton class c(Tℙ^n) ∩ s(X, ℙ^n), and with it
   the Milnor class c_F − c_SM. For hypersurfaces the Milnor class is expressible through
   Milnor-fibre Euler characteristics on strata (Parusiński–Pragacz), which gives a test against
   the Lê-number code.
4. **Excess intersection, by connected component.** In a single ℙⁿ the pushforward of the
   Fulton–MacPherson product X · Y is just deg X · deg Y [ℙ^(dim X + dim Y − n)] (Bézout),
   so a port of `intersectionProduct` there computes nothing new. What is new is the
   contribution of each connected component Z of X ∩ Y, {(1 + H)^(n+1) ∩ s(Z, J(X, Y))} in
   the expected dimension, with J(X, Y) ⊂ ℙ^(2n+1) the join (Fulton, Example 8.4.5): the
   classical excess computations (e.g. the Veronese surface's contribution to conics tangent
   to five conics). `intersectionProduct` proper is worth porting once product ambients exist.
5. **`dualVariety`, `conormalVariety`, `discriminant` (Resultants).** Helmer already computes
   the conormal variety and the polar degrees. The degree of the dual is the top polar degree, and
   the equation is an exact elimination.

### Multiplicities of ideals

6. **`multiplicitySequence`, `jMult` (MultiplicitySequence); `multiplicity` of an m-primary
   ideal (ReesAlgebra).** Gaffney–Gassler Segre numbers of an ideal J along a stratum, by the
   generic-combination slicing that `le_numbers` already performs for the Jacobian ideal (the Lê
   numbers are the Segre numbers of the Jacobian ideal). The exact relation to the
   Achilles–Manaresi multiplicity sequence is to be checked. Use: integral-closure tests via
   Rees–Teissier–Gaffney, which bear directly on Whitney's condition (b).

### Beyond Macaulay2

7. **Euclidean distance and maximum-likelihood degrees of singular varieties.**
   - The generic ED degree of a projective variety is the sum of its polar degrees
     (Draisma–Horobeţ–Ottaviani–Sturmfels–Thomas). Helmer already has those.
   - For singular X, the ED degree is (−1)^{dim X} χ(Eu_X · 1_{X ∖ Q_u}) (Maxim–Rodriguez–Wang),
     and the ML degree has the analogous formula with the coordinate and sum hyperplanes in
     place of Q_u.
   - Macaulay2 covers only special cases (toric varieties in `ToricInvariants`).

### Not within reach, or not worth it

- Aluffi's formula for c_SM of an arbitrary embedded scheme (Forum Math. Sigma 2019) needs a
  Segre class in ℙⁿ × ℙⁿ of a scheme cut out by forms of bidegree (d, 1). Its
  projective degrees count up to about C(2n, n) dⁿ points, so it loses to inclusion–exclusion
  for few generators and to the stratification for many.

- Product and toric ambients (`CharacteristicClasses` supports them). They need multigraded
  slicing. This is worth doing after 3.0.
- `tangentCone` and local standard bases. msolve has no local orderings.
- Chow forms and Hurwitz forms as equations. Their degrees are polar degrees, which Helmer
  already has.
