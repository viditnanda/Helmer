// Shared by the Monte Carlo local and global invariants (not installed).
#pragma once

#include <stdexcept>

#include "helmer/modp.hpp"
#include "helmer/multiplicity.hpp"

#include <algorithm>
#include <string>
#include <vector>

namespace helmer::detail {

using modp::CtxPtr;
using modp::ModGB;
using modp::MPoly;

// Repeat run(p) with fresh primes and random choices until `trials` results agree.
template <class T, class F>
T agree(const LocalOptions& o, const char* what, F&& run) {
  std::vector<std::pair<T, int>> seen;
  int runs = 0, failures = 0, pointless = 0;
  std::string last;
  while (runs < o.max_runs) {
    ++runs;
    try {
      T r = run(modp::random_prime());
      auto it = std::find_if(seen.begin(), seen.end(), [&](auto& s) { return s.first == r; });
      if (it == seen.end()) seen.emplace_back(r, 1), it = seen.end() - 1;
      else it->second++;
      if (it->second >= o.trials) return it->first;
    } catch (const modp::NoPoint& e) {
      --runs;  // a different prime is needed, not a different random choice
      if (++pointless > o.max_pointless_primes) {
        ++runs;
        ++failures;
        last = e.what();
        break;
      }
    } catch (const modp::Unlucky& e) {
      ++failures;
      last = e.what();
    } catch (const modp::Retry& e) {
      ++failures;
      last = e.what();
    }
  }
  throw std::runtime_error(std::string("helmer: ") + what + ": no " + std::to_string(o.trials) +
                           " of " + std::to_string(runs) + " randomised runs agreed (" +
                           std::to_string(failures) + " discarded" +
                           (last.empty() ? std::string() : "; last: " + last) + ")");
}

inline std::vector<MPoly> reduce_all(const Ideal& I, const CtxPtr& C) {
  std::vector<MPoly> out;
  for (auto& g : I.gens()) out.push_back(modp::reduce(g, C));
  return out;
}

inline std::vector<ulong> random_vector(ulong p, int n) {
  std::vector<ulong> v(n);
  for (auto& e : v) e = modp::random_elem(p);
  return v;
}

// For V(Zg) of codimension c in F_p^n (Zg a Gröbner basis): JR = c random combinations of
// the Jacobian rows, and h = det(JR * R2) for a random n x c matrix R2, which vanishes on
// Sing V(Zg) and where the combinations degenerate. With c = 0, JR is empty and h = 1.
struct RegularFrame {
  std::vector<std::vector<MPoly>> JR;
  MPoly h;
};
inline RegularFrame regular_frame(const CtxPtr& C, const std::vector<MPoly>& Zg, int c) {
  const ulong p = C->p;
  const int n = C->n;
  RegularFrame R{std::vector<std::vector<MPoly>>(c, std::vector<MPoly>(n, MPoly(C))),
                 MPoly::constant(C, 1)};
  if (c == 0) return R;
  for (int a = 0; a < c; ++a)
    for (auto& g : Zg) {
      const ulong r = modp::random_elem(p);
      for (int j = 0; j < n; ++j) R.JR[a][j] = R.JR[a][j] + g.derivative(j).scale(r);
    }
  std::vector<std::vector<MPoly>> H(c, std::vector<MPoly>(c, MPoly(C)));
  for (int b = 0; b < c; ++b)
    for (int j = 0; j < n; ++j) {
      const ulong r = modp::random_elem(p);
      for (int a = 0; a < c; ++a) H[a][b] = H[a][b] + R.JR[a][j].scale(r);
    }
  auto hdet = modp::maximal_minors(C, H);
  if (hdet.empty() || hdet[0].is_zero()) throw modp::Retry("degenerate singular-locus element");
  R.h = hdet[0];
  return R;
}

// Checked machine-integer arithmetic for degrees and classes: overflow is an error, never a
// silently wrong answer.
inline long ck_add(long a, long b) {
  long r;
  if (__builtin_add_overflow(a, b, &r)) throw std::overflow_error("helmer: integer overflow");
  return r;
}
inline long ck_mul(long a, long b) {
  long r;
  if (__builtin_mul_overflow(a, b, &r)) throw std::overflow_error("helmer: integer overflow");
  return r;
}

}  // namespace helmer::detail
