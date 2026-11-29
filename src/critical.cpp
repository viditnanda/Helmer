#include "helmer/critical.hpp"

#include "local_common.hpp"

#include <stdexcept>

namespace helmer {

using detail::agree;
using detail::reduce_all;
using modp::CtxPtr;
using modp::ModGB;
using modp::MPoly;

namespace {

// Critical points on V(F)_reg (F radical, in n variables) of a function whose gradient g
// satisfies a_i(x) g_i(x) = b_i(x), by Lagrange multipliers: points (x, lambda) of
//   F = 0,   a_i(x) * sum_k lambda_k JR_k,i(x) = b_i(x)   (i = 1..n)
// in n + c variables, JR = c random combinations of Jacobian rows, off V(h * avoid) with
// h = det(JR * R2) (Sing and the degenerate locus, where the lambda-fibres are not points).
// Equations stay of the degree of the input, unlike the maximal minors of [g ; JR].
template <class Coef>
long critical_count(const CtxPtr& C, const std::vector<MPoly>& F, Coef coef, const MPoly& avoid) {
  const int n = C->n;
  ModGB G = modp::groebner(C, F);
  if (G.unit) return 0;
  const int c = n - modp::dim(G, n);
  auto frame = detail::regular_frame(C, G.polys, c);
  auto Cb = modp::make_ctx(C->p, n + c);
  std::vector<MPoly> emb;
  for (int i = 0; i < n; ++i) emb.push_back(MPoly::var(Cb, i));
  auto lift = [&](const MPoly& f) { return f.compose(Cb, emb); };
  std::vector<MPoly> K;
  for (auto& g : G.polys) K.push_back(lift(g));
  for (int i = 0; i < n; ++i) {
    auto [ai, bi] = coef(i);  // in the small context
    MPoly s(Cb);
    for (int k = 0; k < c; ++k) s = s + MPoly::var(Cb, n + k) * lift(frame.JR[k][i]);
    K.push_back(lift(ai) * s - lift(bi));
  }
  const long L = modp::length_off(Cb, K, lift(frame.h * avoid));
  if (L < 0) throw modp::Retry("critical locus is not finite");
  return L;
}

}  // namespace

long ed_degree(const Ideal& Z, const LocalOptions& o) {
  return agree<long>(o, "ed_degree", [&](ulong p) {
    const int n = Z.ring()->nvars();
    auto C = modp::make_ctx(p, n);
    std::vector<ulong> u(n);
    for (auto& v : u) v = modp::random_elem(p);
    // gradient of sum (x_i - u_i)^2 / 2 is x_i - u_i
    auto coef = [&](int i) {
      return std::pair<MPoly, MPoly>{MPoly::constant(C, 1),
                                     MPoly::var(C, i) - MPoly::constant(C, u[i])};
    };
    return critical_count(C, reduce_all(Z, C), coef, MPoly::constant(C, 1));
  });
}

long ml_degree(const Ideal& X, const LocalOptions& o) {
  if (!X.is_homogeneous()) throw std::invalid_argument("helmer: ml_degree: X must be homogeneous");
  return agree<long>(o, "ml_degree", [&](ulong p) {
    const int n = X.ring()->nvars();
    auto C = modp::make_ctx(p, n);
    auto F = reduce_all(X, C);
    MPoly sum = MPoly::constant(C, p - 1);  // the chart sum_i x_i = 1
    for (int j = 0; j < n; ++j) sum = sum + MPoly::var(C, j);
    F.push_back(sum);
    std::vector<ulong> u(n);
    for (auto& v : u) v = modp::random_unit(p);
    // gradient of sum u_i log x_i is u_i / x_i: x_i g_i = u_i (so x_i != 0 automatically)
    auto coef = [&](int i) {
      return std::pair<MPoly, MPoly>{MPoly::var(C, i), MPoly::constant(C, u[i])};
    };
    return critical_count(C, F, coef, MPoly::constant(C, 1));
  });
}

}  // namespace helmer
