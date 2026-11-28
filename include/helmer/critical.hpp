// Euclidean distance and maximum likelihood degrees, as counts of critical points.
//
// Both count the critical points on V(Z)_reg of a function, by Lagrange multipliers: the
// points (x, lambda) with grad = sum_k lambda_k JR_k (JR = c random combinations of the
// Jacobian rows, c = codim), in n + c variables, away from V(h) (h vanishing on Sing and
// where the combinations degenerate). The equations keep the degrees of the input; the
// maximal minors of [grad ; JR] do not, and run out of memory already for ML degrees of
// 4 x 4 determinants. Monte Carlo like the global
// polar degrees: lengths modulo random primes for random data u, until `trials` agree.
#pragma once

#include "helmer/multiplicity.hpp"

namespace helmer {

// ED degree of V(Z) ⊂ C^n (Z radical, pure dimension): the number of critical points of
// sum_i (x_i - u_i)^2 on the regular locus for general u. For a projective variety pass its
// homogeneous ideal: this is the ED degree of the affine cone, as in
// Draisma–Horobeţ–Ottaviani–Sturmfels–Thomas.
long ed_degree(const Ideal& Z, const LocalOptions& o = {});

// ML degree of the projective variety V(X) ⊂ P^N (X homogeneous, radical, pure dimension):
// the number of critical points of sum_i u_i log x_i - u_+ log(sum_i x_i) on the regular
// part of V(X) off the coordinate hyperplanes and V(sum x_i), for general u
// (Catanese–Hoşten–Khetan–Sturmfels, Huh–Sturmfels).
long ml_degree(const Ideal& X, const LocalOptions& o = {});

}  // namespace helmer
