// Segre classes of projective schemes and their consequences, by projective degrees.
//
// Let X ⊂ Y ⊂ P^N be closed subschemes cut out by homogeneous ideals, m = dim Y, and let
// d be the largest degree of the given generators of X. The degree-d part of the ideal
// of X defines a rational map phi: Y --> P^r with base scheme X ∩ Y. On the blow-up
// pi: Y~ -> Y along X ∩ Y, with h the pulled-back hyperplane class, E the exceptional
// divisor and l = d h - E the class pulled back from P^r, the projective degrees are
//     g_i = ∫_{Y~} h^i l^(m-i),   i = 0..m   (g_m = deg Y~ = deg of the part of Y off X),
// and g_i is the number of points, counted with multiplicity, of
//     Y ∩ (i general hyperplanes) ∩ (m - i general elements of I(X)_d)  outside X.
// Fulton's Corollary 4.2.2, s(X, Y) = sum_{j >= 1} (-1)^(j-1) pi_*(E^j), with E = d h - l
// gives the degree of the dimension-k part of s(X, Y) for k < m as
//     (-1)^(j-1) sum_{t=0}^{j} C(j, t) d^(j-t) (-1)^t g_(m-t),   j = m - k.
// (Aluffi; Harris–Helmer, Math. Comp. 2020.) Components of Y of top dimension contained in
// X contribute their degree (with multiplicity) to the dimension-m part (Fulton, Lemma
// 4.2); lower-dimensional components of Y contained in X are not counted.
//
// Each g_i is the length of a zero-dimensional scheme in a general affine chart, away from
// V(f) for a general f in I(X); like multiplicity.hpp this is Monte Carlo, computed modulo
// random primes with random choices until `trials` runs agree.
#pragma once

#include "helmer/multiplicity.hpp"

#include <vector>

namespace helmer {

// Projective degrees [g_0, ..., g_m] of the rational map Y --> P^r defined by the
// degree-d part of the ideal X (d = largest degree of X's generators), as above; when X's
// generators all have degree d they define the map themselves. g_m = deg Y (off X), and
// g_0 = deg(phi) deg(image) when phi is generically finite. Empty if V(Y) is empty.
// Macaulay2's Cremona lists the same numbers in reverse order.
std::vector<long> projective_degrees(const Ideal& X, const Ideal& Y, const LocalOptions& o = {});

// Degrees [s_0, ..., s_N] of the dimension-k parts of the Segre class s(X ∩ Y, Y), pushed
// forward to A_*(P^N). X and Y homogeneous in the same ring; Y = (0) for P^N.
std::vector<long> segre_class(const Ideal& X, const Ideal& Y, const LocalOptions& o = {});

// Degrees [c_0, ..., c_N] of the Chern–Fulton class c(T P^N) ∩ s(X, P^N).
std::vector<long> chern_fulton_class(const Ideal& X, const LocalOptions& o = {});

// Degrees [c_0, ..., c_N] of the Chern–Schwartz–MacPherson class of the support of the
// projective hypersurface V(f) (f homogeneous, non-constant), by Aluffi's formula
// (Trans. AMS 351, 1999, Theorem I.4)
//     c_SM(X) = c(T P^N) ∩ ( s(X, P^N) + c(L)^{-1} ∩ (s(Y, P^N)^∨ ⊗ L) ),
// L = O(deg f), Y the singular subscheme V(∂f/∂x_i). For a class a = sum_i a^i of
// codimension-i parts, a^∨ = sum (-1)^i a^i and a ⊗ L = sum c(L)^{-i} ∩ a^i.
std::vector<long> hypersurface_csm_class(const Poly& f, const LocalOptions& o = {});

// The same for an affine hypersurface V(f) ⊂ A^n, as the class of its indicator in
// A_*(P^n) (A^n ⊂ P^n the chart x_0 ≠ 0, as csm_class): c_SM(closure) minus c_SM of the
// part at infinity V(top-degree form of f) ⊂ P^(n-1).
std::vector<long> affine_hypersurface_csm_class(const Poly& f, const LocalOptions& o = {});

// c_SM of the support of V(X) by inclusion–exclusion over the given generators f_1..f_r:
// 1_{∩ V(f_i)} = sum_{S ≠ ∅} (-1)^(|S|+1) 1_{V(prod_{i in S} f_i)}, each term by
// (affine_)hypersurface_csm_class on the squarefree part. 2^r - 1 hypersurfaces.
std::vector<long> csm_class_inclusion_exclusion(const Ideal& X, bool projective = true,
                                                const LocalOptions& o = {});

}  // namespace helmer
