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

// Critical points on V(F)_reg (F radical) of a function with gradient row G (built from
// the Gröbner basis by make_row), off V(avoid). -1 if V(F) is empty.
template <class Row>
long critical_count(const CtxPtr& C, const std::vector<MPoly>& F, Row make_row,
                    const MPoly& avoid) {
  const int n = C->n;
  ModGB G = modp::groebner(C, F);
  if (G.unit) return 0;
  const int c = n - modp::dim(G, n);
  auto frame = detail::regular_frame(C, G.polys, c);
  std::vector<std::vector<MPoly>> M{make_row()};
  for (auto& r : frame.JR) M.push_back(r);
  auto K = G.polys;
  for (auto& f : modp::maximal_minors(C, M)) K.push_back(f);
  const long L = modp::length_off(C, K, frame.h * avoid);
  if (L < 0) throw modp::Retry("critical locus is not finite");
  return L;
}

}  // namespace

long ed_degree(const Ideal& Z, const LocalOptions& o) {
  return agree<long>(o, "ed_degree", [&](ulong p) {
    const int n = Z.ring()->nvars();
    auto C = modp::make_ctx(p, n);
    auto row = [&] {
      std::vector<MPoly> g;
      for (int j = 0; j < n; ++j)
        g.push_back(MPoly::var(C, j) - MPoly::constant(C, modp::random_elem(p)));
      return g;
    };
    return critical_count(C, reduce_all(Z, C), row, MPoly::constant(C, 1));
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
    MPoly prod = MPoly::constant(C, 1);
    for (int j = 0; j < n; ++j) prod = prod * MPoly::var(C, j);
    // gradient of sum u_i log x_i, times prod x_j: u_i prod_{j != i} x_j
    auto row = [&] {
      std::vector<MPoly> g;
      for (int i = 0; i < n; ++i) {
        MPoly t = MPoly::constant(C, modp::random_unit(p));
        for (int j = 0; j < n; ++j)
          if (j != i) t = t * MPoly::var(C, j);
        g.push_back(std::move(t));
      }
      return g;
    };
    return critical_count(C, F, row, prod);
  });
}

}  // namespace helmer
