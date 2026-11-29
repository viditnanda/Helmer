#include "helmer/multiplicity.hpp"

#include "helmer/modp.hpp"
#include "local_common.hpp"

#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>

#include <algorithm>
#include <functional>
#include <map>
#include <tuple>

namespace helmer {

using modp::CtxPtr;
using modp::ModGB;
using modp::MPoly;

namespace {

using detail::agree;
using detail::random_vector;
using detail::reduce_all;

// The univariate polynomial in variable `v` of a block basis eliminating the others,
// with v moved last; or nothing.
bool eliminant(const CtxPtr& C, const std::vector<MPoly>& F, int v, nmod_poly_t P) {
  const int m = C->n;
  std::vector<MPoly> perm;  // swap v and m-1
  for (int i = 0; i < m; ++i) perm.push_back(MPoly::var(C, i == v ? m - 1 : i == m - 1 ? v : i));
  std::vector<MPoly> G;
  for (auto& f : F) G.push_back(f.compose(C, perm));
  ModGB B = modp::groebner(C, G, m - 1);
  if (B.unit) return false;
  for (auto& g : B.polys) {
    bool uni = true;
    for (int i = 0; i < m - 1 && uni; ++i) uni = g.degree_in(i) <= 0;
    if (!uni || g.total_degree() <= 0) continue;
    nmod_poly_zero(P);
    std::vector<ulong> e(m);
    for (long t = 0; t < g.nterms(); ++t) {
      nmod_mpoly_get_term_exp_ui(e.data(), g.raw(), t, C->ctx);
      nmod_poly_set_coeff_ui(P, e[m - 1],
                             nmod_mpoly_get_term_coeff_ui(g.raw(), t, C->ctx));
    }
    return true;
  }
  return false;
}

std::vector<ulong> roots(const nmod_poly_t P) {
  nmod_poly_factor_t fac;
  nmod_poly_factor_init(fac);
  nmod_poly_roots(fac, P, 0);
  std::vector<ulong> r;
  for (slong i = 0; i < fac->num; ++i) {  // factors x - r, monic
    ulong c0 = nmod_poly_get_coeff_ui(fac->p + i, 0);
    r.push_back(c0 == 0 ? 0 : P->mod.n - c0);
  }
  nmod_poly_factor_clear(fac);
  return r;
}

// A general F_p-point of V(F), F a Gröbner basis of an ideal of dimension k: slice by k
// random affine hyperplanes (parametrised: x = b + B u), take an F_p-root of the
// eliminant in the last slice coordinate, and solve for the others.
std::optional<std::vector<ulong>> general_point(const CtxPtr& C, const ModGB& GX, int k) {
  const int n = C->n;
  const ulong p = C->p;
  if (k < 0) throw std::invalid_argument("helmer: the subvariety is empty");
  if (k == n) return random_vector(p, n);
  const int m = n - k;
  auto Cu = modp::make_ctx(p, m);
  nmod_poly_t P;
  nmod_poly_init(P, p);
  for (int attempt = 0; attempt < (k == 0 ? 1 : 12); ++attempt) {
    auto img = modp::random_affine_map(Cu, random_vector(p, n), n);
    std::vector<MPoly> S;
    for (auto& g : GX.polys) S.push_back(g.compose(Cu, img));
    if (!eliminant(Cu, S, m - 1, P)) continue;
    auto rs = roots(P);
    if (rs.empty()) continue;
    const ulong r = rs[modp::random_elem(rs.size())];
    auto S2 = S;
    S2.push_back(MPoly::var(Cu, m - 1) - MPoly::constant(Cu, r));
    // Coordinates: from linear basis elements when the point is reduced, else from
    // the eliminant in each coordinate (a power of u_v - c).
    std::vector<long> u(m, -1);
    u[m - 1] = static_cast<long>(r);
    ModGB B = modp::groebner(Cu, S2);
    if (B.unit) continue;
    for (size_t g = 0; g < B.polys.size(); ++g) {
      const MPoly& f = B.polys[g];
      if (f.total_degree() != 1) continue;
      int v = -1;
      for (int i = 0; i < m; ++i)
        if (B.lead[g][i]) v = i;
      if (v < 0) continue;
      bool only = true;  // f = a u_v + c, after reduction
      for (int i = 0; i < m && only; ++i)
        if (i != v && f.degree_in(i) > 0) only = false;
      if (!only) continue;
      std::vector<ulong> zero(m, 0), unit(m, 0);
      unit[v] = 1;
      ulong c = f.eval(zero), a = (f.eval(unit) + p - c) % p;
      u[v] = static_cast<long>(n_mulmod2_preinv(p - c, n_invmod(a, p), p, n_preinvert_limb(p)));
    }
    bool ok = true;
    for (int v = 0; v < m - 1 && ok; ++v) {
      if (u[v] >= 0) continue;
      if (!eliminant(Cu, S2, v, P)) { ok = false; break; }
      auto rv = roots(P);
      if (rv.size() != 1) { ok = false; break; }
      u[v] = static_cast<long>(rv[0]);
    }
    if (!ok) continue;
    std::vector<ulong> uu(u.begin(), u.end()), x(n);
    for (int i = 0; i < n; ++i) x[i] = img[i].eval(uu);
    nmod_poly_clear(P);
    return x;
  }
  nmod_poly_clear(P);
  return std::nullopt;
}

// Multiplicity at the origin of V(G) : h^∞ in slice coordinates z (Cz), where the slice
// has dimension n - w + 1 (a general linear space through the point; all of k^n if w = 0)
// and w is the local dimension expected at the origin. 0 if the origin is not on a
// The length at the origin of F, which must be zero-dimensional there (it may have
// positive-dimensional components elsewhere).
long local_length_at_origin(const CtxPtr& Cz, const std::vector<MPoly>& Cl) {
  const int s = Cz->n;
  // L_N = length of O/(I + (z_1^N, ..., z_s^N)) is non-decreasing; L_N = L_2N forces
  // I + (z^N) = I + (z^(N+1)) locally, so (z^N) ⊂ I by Nakayama: the origin is isolated and
  // L_N is the local length. Doubling N needs only s extra generators per step and no a
  // priori bound. If L is still growing at N = T, decide isolatedness once: the origin is
  // isolated iff Cl : l^infinity does not vanish there for a general linear l through it.
  // That saturation is global (it sees every far-away point of V(Cl)), so T is scaled to the
  // input, 4 s max deg Cl; T only decides when to pay for the test, not the answer.
  long T = 64;
  for (auto& f : Cl) T = std::max<long>(T, 4L * s * static_cast<long>(f.total_degree()));
  bool tested = false;
  long prev = -1;
  for (long N = 1; N <= (1L << 40); N *= 2) {
    auto F = Cl;
    for (int i = 0; i < s; ++i) {
      MPoly t = MPoly::constant(Cz, 1), zi = MPoly::var(Cz, i);
      for (long e = N; e; e >>= 1) {  // t = z_i^N by repeated squaring
        if (e & 1) t = t * zi;
        zi = zi * zi;
      }
      F.push_back(std::move(t));
    }
    const long L = modp::length(Cz, F);
    if (L < 0) throw modp::Retry("local length at the origin is not finite");
    if (L == prev) return L;
    prev = L;
    if (!tested && N >= T) {
      tested = true;
      MPoly l(Cz);
      for (int i = 0; i < s; ++i) l = l + MPoly::var(Cz, i).scale(modp::random_unit(Cz->p));
      bool through = true;
      for (auto& f : modp::saturate(Cz, Cl, l)) through = through && f.constant_term() == 0;
      if (through) throw modp::NotIsolated();
    }
  }
  // Reached only if the isolatedness test was unlucky (a component through 0 inside V(l)).
  throw modp::Retry("local length did not stabilise");
}

// w-dimensional part.
long local_mult(const CtxPtr& Cz, const std::vector<MPoly>& G, const MPoly* h, int w) {
  const int s = Cz->n;
  auto at_origin = [](const std::vector<MPoly>& F) {
    for (auto& f : F)
      if (f.constant_term() != 0) return false;
    return true;
  };
  if (w == 0) {
    auto Cl = h ? modp::saturate(Cz, G, *h) : G;
    if (!at_origin(Cl)) return 0;
    return local_length_at_origin(Cz, Cl);
  }
  MPoly sat = MPoly::var(Cz, 0);
  if (h) sat = sat * *h;
  auto Cl = modp::saturate(Cz, G, sat);
  if (Cl.empty()) return s == 1 ? 1 : 0;
  if (!at_origin(Cl)) return 0;
  if (s == 1) return 1;
  auto Z = Cl;
  Z.push_back(MPoly::var(Cz, 1));
  const long tot = modp::length(Cz, Z);
  if (tot >= 0) {
    const long off = modp::length_off(Cz, Z, MPoly::var(Cz, 0));
    if (off < 0) throw modp::Retry("hyperplane section is not zero-dimensional");
    return tot - off;
  }
  // Components of larger dimension away from the origin (Y not equidimensional): the
  // length of the curve germ's section at the origin only.
  return local_length_at_origin(Cz, Z);
}

long multiplicity_run(const Ideal& X, const Ideal& Y, ulong p) {
  const int n = X.ring()->nvars();
  auto C = modp::make_ctx(p, n);
  ModGB GX = modp::groebner(C, reduce_all(X, C));
  const int k = modp::dim(GX, n);
  ModGB GY = modp::groebner(C, reduce_all(Y, C));
  if (GY.unit) return 0;
  const int m = modp::dim(GY, n);
  if (k > m) return 0;
  auto x = general_point(C, GX, k);
  if (!x) throw modp::NoPoint();
  for (auto& g : GY.polys)
    if (g.eval(*x) != 0) return 0;
  for (int w = m; w >= k; --w) {
    auto Cz = modp::make_ctx(p, w >= 1 ? n - w + 1 : n);
    auto img = modp::random_affine_map(Cz, *x, n);
    std::vector<MPoly> G;
    for (auto& g : GY.polys) G.push_back(g.compose(Cz, img));
    if (long e = local_mult(Cz, G, nullptr, w)) return e;
  }
  throw modp::Retry("no local dimension found");
}

// Entries ws (dimensions) of the polar sequence (all if empty); -1 for the others.
// The polar locus is saturated by h = det(JR * R2), a combination of c-minors vanishing
// on Sing Z; with it the minor equations behave like Lagrange equations grad = mu * a,
// which is much cheaper for F4 than saturating by low-degree equations of Sing Z.
std::vector<long> polar_run(const Ideal& X, const Ideal& Z, ulong p, const std::vector<int>& ws) {
  const int n = X.ring()->nvars();
  auto C = modp::make_ctx(p, n);
  ModGB GZ = modp::groebner(C, reduce_all(Z, C));
  if (GZ.unit) throw std::invalid_argument("helmer: polar_sequence: Z is empty");
  const int d = modp::dim(GZ, n), c = n - d;
  std::vector<long> seq(d + 1, -1);
  std::vector<char> want(d + 1, ws.empty());
  for (int w : ws)
    if (0 <= w && w <= d) want[w] = 1;
  for (int w = 0; w <= d; ++w)
    if (want[w]) seq[w] = 0;
  ModGB GX = modp::groebner(C, reduce_all(X, C));
  const int k = modp::dim(GX, n);
  if (k > d) return seq;
  auto x = general_point(C, GX, k);
  if (!x) throw modp::NoPoint();
  for (auto& g : GZ.polys)
    if (g.eval(*x) != 0) return seq;
  const auto& Zg = GZ.polys;
  long seq_d = -1;
  // c rows of random combinations of the Jacobian rows, and a random n x c matrix for
  // one c-minor-type element h = det(JR * R2) vanishing on Sing Z.
  std::vector<std::vector<MPoly>> JR(c, std::vector<MPoly>(n, MPoly(C)));
  for (int a = 0; a < c; ++a)
    for (auto& g : Zg) {
      const ulong r = modp::random_elem(p);
      for (int j = 0; j < n; ++j) JR[a][j] = JR[a][j] + g.derivative(j).scale(r);
    }
  std::vector<std::vector<ulong>> R2(n, std::vector<ulong>(c));
  for (auto& row : R2)
    for (auto& e : row) e = modp::random_elem(p);
  // Entries w < d with w <= k = dim X vanish: for w < k the polar variety is too small
  // to contain X; for w = k it is the closure of a w-dimensional subset of Z_reg, so it
  // contains X only as a component, impossible if X ⊆ Sing Z, while if X meets Z_reg a
  // generic projection is submersive at a general point of X. Likewise every entry
  // w < d vanishes when e_X(Z) = 1 (x a smooth point). So compute entry d first.
  bool need_lower = false;
  for (int w = k + 1; w < d; ++w) need_lower |= static_cast<bool>(want[w]);
  for (int l = d + 1; l >= 1; --l) {
    const int w = l - 1;
    if (w < d && (w <= k || !want[w])) continue;
    if (w == d && !want[d] && !need_lower) continue;
    if (w < d && seq_d == 1) break;
    auto Cz = modp::make_ctx(p, w >= 1 ? n - w + 1 : n);
    auto img = modp::random_affine_map(Cz, *x, n);
    std::vector<MPoly> G;
    for (auto& g : Zg) G.push_back(g.compose(Cz, img));
    std::vector<std::vector<MPoly>> JRz(c);
    for (int a = 0; a < c; ++a)
      for (int j = 0; j < n; ++j) JRz[a].push_back(JR[a][j].compose(Cz, img));
    std::optional<MPoly> h;
    if (c >= 1) {
      std::vector<std::vector<MPoly>> H(c, std::vector<MPoly>(c, MPoly(Cz)));
      for (int a = 0; a < c; ++a)
        for (int b = 0; b < c; ++b)
          for (int j = 0; j < n; ++j) H[a][b] = H[a][b] + JRz[a][j].scale(R2[j][b]);
      auto det = modp::maximal_minors(Cz, H);
      if (det.empty()) throw modp::Retry("degenerate singular-locus element");
      h = det[0];
    }
    if (c + l <= n) {  // rank [A_l ; JR] < c + l, constant rows first
      std::vector<std::vector<MPoly>> M;
      for (int r = 0; r < l; ++r) {
        M.emplace_back();
        for (int j = 0; j < n; ++j) M.back().push_back(MPoly::constant(Cz, modp::random_elem(p)));
      }
      for (auto& row : JRz) M.push_back(row);
      for (auto& f : modp::maximal_minors(Cz, M)) G.push_back(f);
    }
    const long e = local_mult(Cz, G, h ? &*h : nullptr, w);
    if (w == d) seq_d = e;
    if (want[w]) seq[w] = e;
  }
  return seq;
}

// A general point x of V(X) on V(f) (f the single generator of F), or nothing if f does
// not vanish there; and the directional derivatives of f along the columns a_0..a_{N-1}
// of a random matrix (partials in generic linear coordinates z centred at x).
struct FPoint {
  std::vector<ulong> x;
  std::vector<std::vector<ulong>> a;  // a[i] = direction of z_i
  std::vector<MPoly> D;              // D[i] = derivative of f along a[i]
};

std::optional<FPoint> f_point(const CtxPtr& C, const MPoly& f, const Ideal& X) {
  const int N = C->n;
  ModGB GX = modp::groebner(C, reduce_all(X, C));
  auto x = general_point(C, GX, modp::dim(GX, N));
  if (!x) throw modp::NoPoint();
  if (f.eval(*x) != 0) return std::nullopt;
  FPoint P{*x, {}, {}};
  for (int i = 0; i < N; ++i) {
    P.a.push_back(random_vector(C->p, N));
    MPoly d(C);
    for (int j = 0; j < N; ++j) d = d + f.derivative(j).scale(P.a[i][j]);
    P.D.push_back(std::move(d));
  }
  return P;
}

// lambda^0, ..., lambda^s at a general point of V(X) (Massey), s the dimension of the
// critical locus; lambda^k = i_p(Gamma^{k+1} ∩ H_k, V(d_k f)) - e_p(Gamma^k), with
// Gamma^k = closure of V(d_k f, ..., d_n f) minus Sigma f and H_k = V(z_0, ..., z_{k-1}).
std::vector<long> le_run(const Poly& fq, const Ideal& X, ulong p) {
  const int N = X.ring()->nvars();
  auto C = modp::make_ctx(p, N);
  MPoly f = modp::reduce(fq, C);
  auto P = f_point(C, f, X);
  if (!P) throw std::invalid_argument("helmer: le_numbers: f does not vanish on V(X)");
  std::vector<MPoly> J{f};
  for (int j = 0; j < N; ++j) J.push_back(f.derivative(j));
  ModGB GS = modp::groebner(C, J);
  const int s = GS.unit ? -1 : modp::dim(GS, N);
  std::vector<long> lambda;
  for (int k = 0; k <= s; ++k) {
    // term 1, on H_k with coordinates u_k..u_{N-1} along a_k..a_{N-1}
    auto Cu = modp::make_ctx(p, N - k);
    std::vector<MPoly> img;
    for (int j = 0; j < N; ++j) {
      MPoly e = MPoly::constant(Cu, P->x[j]);
      for (int i = k; i < N; ++i) e = e + MPoly::var(Cu, i - k).scale(P->a[i][j]);
      img.push_back(std::move(e));
    }
    std::vector<MPoly> G;
    for (int i = k + 1; i < N; ++i) G.push_back(P->D[i].compose(Cu, img));
    MPoly h(Cu);
    for (int i = 0; i <= k; ++i) h = h + P->D[i].compose(Cu, img).scale(modp::random_elem(p));
    MPoly l(Cu);
    for (int i = 0; i < N - k; ++i) l = l + MPoly::var(Cu, i).scale(modp::random_elem(p));
    long term1 = 0;
    auto Cl = G.empty() ? std::vector<MPoly>{} : modp::saturate(Cu, G, h * l);
    bool through = true;
    for (auto& g : Cl)
      if (g.constant_term() != 0) through = false;
    if (through) {
      auto Z = Cl;
      Z.push_back(P->D[k].compose(Cu, img));
      const long tot = modp::length(Cu, Z);
      if (tot < 0) throw modp::Retry("polar curve section is not zero-dimensional");
      MPoly l2(Cu);
      for (int i = 0; i < N - k; ++i) l2 = l2 + MPoly::var(Cu, i).scale(modp::random_elem(p));
      term1 = tot - modp::length_off(Cu, Z, l2);
    }
    // term 2: the multiplicity at p of Gamma^k (empty for k = 0 near p)
    long term2 = 0;
    if (k >= 1) {
      auto Cz = modp::make_ctx(p, N - k + 1);
      auto im2 = modp::random_affine_map(Cz, P->x, N);
      std::vector<MPoly> G2;
      for (int i = k; i < N; ++i) G2.push_back(P->D[i].compose(Cz, im2));
      MPoly h2(Cz);
      for (int i = 0; i < k; ++i) h2 = h2 + P->D[i].compose(Cz, im2).scale(modp::random_elem(p));
      term2 = local_mult(Cz, G2, &h2, k);
    }
    lambda.push_back(term1 - term2);
  }
  while (!lambda.empty() && lambda.back() == 0) lambda.pop_back();
  return lambda;
}

// Milnor numbers of f restricted to general i-planes through a general point of V(X),
// i = 0..N (Teissier's mu*); -1 where the restriction has a non-isolated singularity.
std::vector<long> sectional_run(const Poly& fq, const Ideal& X, ulong p) {
  const int N = X.ring()->nvars();
  auto C = modp::make_ctx(p, N);
  MPoly f = modp::reduce(fq, C);
  auto P = f_point(C, f, X);
  if (!P) throw std::invalid_argument("helmer: sectional_milnor_numbers: f does not vanish on V(X)");
  std::vector<long> mu{1};
  for (int i = 1; i <= N; ++i) {
    auto Cu = modp::make_ctx(p, i);
    auto img = modp::random_affine_map(Cu, P->x, N);
    MPoly g = f.compose(Cu, img);
    std::vector<MPoly> Jg;
    for (int j = 0; j < i; ++j) Jg.push_back(g.derivative(j));
    try {
      mu.push_back(local_mult(Cu, Jg, nullptr, 0));
    } catch (const modp::NotIsolated&) {
      mu.push_back(-1);  // not an isolated critical point
    }
  }
  return mu;
}

}  // namespace

long multiplicity(const Ideal& X, const Ideal& Y, const LocalOptions& o) {
  if (X.ring() != Y.ring()) throw std::invalid_argument("helmer: multiplicity: different rings");
  return agree<long>(o, "multiplicity", [&](ulong p) { return multiplicity_run(X, Y, p); });
}

bool contained(const Ideal& X, const Ideal& Y, const LocalOptions& o) {
  if (X.ring() != Y.ring()) throw std::invalid_argument("helmer: contained: different rings");
  return agree<bool>(o, "contained", [&](ulong p) {
    const int n = X.ring()->nvars();
    auto C = modp::make_ctx(p, n);
    auto Xp = reduce_all(X, C);
    MPoly h(C);
    for (auto& g : reduce_all(Y, C)) h = h + g.scale(modp::random_elem(p));
    return modp::in_radical(C, Xp, h);
  });
}

bool in_singular_locus(const Ideal& X, const Ideal& Y, const LocalOptions& o) {
  return multiplicity(X, Y, o) > 1;
}

std::vector<long> polar_sequence(const Ideal& X, const Ideal& Z, const LocalOptions& o) {
  if (X.ring() != Z.ring()) throw std::invalid_argument("helmer: polar_sequence: different rings");
  return agree<std::vector<long>>(o, "polar_sequence", [&](ulong p) { return polar_run(X, Z, p, {}); });
}

long polar_multiplicity(const Ideal& X, const Ideal& Z, int w, const LocalOptions& o) {
  if (X.ring() != Z.ring()) throw std::invalid_argument("helmer: polar_multiplicity: different rings");
  return agree<long>(o, "polar_multiplicity", [&](ulong p) {
    auto s = polar_run(X, Z, p, {w});
    return w >= 0 && w < static_cast<int>(s.size()) ? s[w] : 0L;
  });
}

Stratification min_coarsen(const Stratification& S, const LocalOptions& o,
                           const std::function<void(const std::string&)>& log) {
  struct Stratum {
    int dim;
    Ideal I;
  };
  std::vector<Stratum> all;
  for (auto& [d, L] : S.strata)
    for (auto& I : L) all.push_back({d, I});
  std::stable_sort(all.begin(), all.end(), [](auto& a, auto& b) { return a.dim > b.dim; });
  const size_t N = all.size();
  // above[i][j]: closure of i contains closure of j (ideal of i inside ideal of j: primes)
  std::map<std::pair<size_t, size_t>, bool> above_cache;
  auto above = [&](size_t i, size_t j) {
    auto key = std::make_pair(i, j);
    auto it = above_cache.find(key);
    if (it != above_cache.end()) return it->second;
    bool r = all[i].dim > all[j].dim && all[j].I.contains(all[i].I);
    above_cache[key] = r;
    return r;
  };
  std::map<std::tuple<size_t, size_t, int>, long> polar_cache;
  auto polar = [&](size_t x, size_t z, int w) {
    auto key = std::make_tuple(x, z, w);
    auto it = polar_cache.find(key);
    if (it != polar_cache.end()) return it->second;
    long r = agree<long>(o, "polar_multiplicity", [&](ulong p) {
      return polar_run(all[x].I, all[z].I, p, {w})[w];
    });
    polar_cache[key] = r;
    return r;
  };
  // Polar sequences of z along x and along y, entry by entry, cheapest-first order
  // (top dimension, i.e. the multiplicity, then upwards from points); stops at the
  // first difference.
  auto same_polar = [&](size_t x, size_t y, size_t z) {
    const int d = all[z].dim + (S.projective ? 1 : 0);
    std::vector<int> order{d};  // entries w <= dim X vanish for both (see polar_run)
    for (int w = std::max(all[x].dim + (S.projective ? 1 : 0) + 1, 1); w < d; ++w) order.push_back(w);
    for (int w : order)
      if (polar(x, z, w) != polar(y, z, w)) return false;
    return true;
  };
  std::vector<size_t> kept;
  for (size_t j = 0; j < N; ++j) {
    std::vector<size_t> cont;
    for (size_t i : kept)
      if (above(i, j)) cont.push_back(i);
    auto keep = [&](const std::string& why) {
      if (log) log("keep " + all[j].I.str() + ": " + why);
      kept.push_back(j);
    };
    if (cont.empty()) {
      kept.push_back(j);
      continue;
    }
    // the unique smallest stratum above j, below every other one above j
    size_t y = cont[0];
    for (size_t i : cont)
      if (all[i].dim < all[y].dim) y = i;
    bool unique = true;
    for (size_t i : cont)
      if (i != y && !above(i, y)) { unique = false; break; }
    if (!unique) { keep("in the closures of several strata"); continue; }
    if (multiplicity(all[j].I, all[y].I, o) != 1) { keep("singular point of " + all[y].I.str()); continue; }
    bool same = true;
    for (size_t z : cont) {
      if (z == y) continue;
      if (!same_polar(j, y, z)) {
        keep("polar multiplicities of " + all[z].I.str() + " jump");
        same = false;
        break;
      }
    }
    if (!same) continue;
    if (log) log("merge " + all[j].I.str() + " into " + all[y].I.str());
  }
  Stratification out{S.ring, S.projective, {}};
  for (auto& [d, L] : S.strata) out.strata[d];  // keep every dimension key
  for (size_t i : kept) out.strata[all[i].dim].push_back(all[i].I);
  return out;
}

}  // namespace helmer

namespace helmer {

std::vector<long> le_numbers(const Poly& f, const Ideal& X, const LocalOptions& o) {
  return agree<std::vector<long>>(o, "le_numbers", [&](ulong p) { return le_run(f, X, p); });
}

long milnor_fibre_euler_characteristic(const Poly& f, const Ideal& X, const LocalOptions& o) {
  auto lambda = le_numbers(f, X, o);
  const int n = X.ring()->nvars() - 1;
  long chi = 1;
  for (int k = 0; k < static_cast<int>(lambda.size()); ++k) chi += ((n - k) % 2 ? -1 : 1) * lambda[k];
  return chi;
}

std::vector<long> sectional_milnor_numbers(const Poly& f, const Ideal& X, const LocalOptions& o) {
  return agree<std::vector<long>>(o, "sectional_milnor_numbers",
                                  [&](ulong p) { return sectional_run(f, X, p); });
}

namespace {
// mu (tjurina = false) or tau of f at the rational point a: the local length at the origin
// of (df) or (f - f(a), df) after translating a to 0, by the doubling search.
long local_algebra_length(const Poly& f, const std::vector<Poly>& a, bool tjurina,
                          const LocalOptions& o) {
  const auto& R = f.ring();
  const int n = R->nvars();
  if (static_cast<int>(a.size()) != n)
    throw std::invalid_argument("helmer: the point needs one coordinate per variable");
  std::vector<Poly> images;
  for (int i = 0; i < n; ++i) {
    if (!a[i].is_constant()) throw std::invalid_argument("helmer: point coordinates must be constants");
    images.push_back(Poly::var(R, i) + a[i]);
  }
  const Poly g = f.compose(images);
  std::vector<Poly> J;
  for (int i = 0; i < n; ++i) J.push_back(g.derivative(i));
  if (tjurina) J.push_back(g - g.compose(std::vector<Poly>(n, Poly::constant(R, 0))));  // g - g(0)
  return agree<long>(o, tjurina ? "tjurina_number" : "milnor_number", [&](ulong p) {
    auto C = modp::make_ctx(p, n);
    std::vector<MPoly> F;
    for (auto& h : J)
      if (!h.is_zero()) F.push_back(modp::reduce(h, C));
    try {
      return local_length_at_origin(C, F);
    } catch (const modp::NotIsolated&) {
      throw std::domain_error("helmer: the point is not an isolated critical point");
    }
  });
}
}  // namespace

long milnor_number(const Poly& f, const std::vector<Poly>& a, const LocalOptions& o) {
  return local_algebra_length(f, a, false, o);
}

long tjurina_number(const Poly& f, const std::vector<Poly>& a, const LocalOptions& o) {
  return local_algebra_length(f, a, true, o);
}

}  // namespace helmer
