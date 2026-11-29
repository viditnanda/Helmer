#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "helmer/certify.hpp"
#include "helmer/multiplicity.hpp"
#include "helmer/characteristic.hpp"
#include "helmer/segre.hpp"
#include "helmer/critical.hpp"
#include "helmer/whitney.hpp"

namespace py = pybind11;
using namespace helmer;

namespace {

RingPtr ring_from(py::object vars) {
  std::vector<std::string> names;
  if (py::isinstance<py::str>(vars)) {
    std::string s = vars.cast<std::string>();
    std::string cur;
    for (char c : s) {
      if (c == ',' || c == ' ') {
        if (!cur.empty()) names.push_back(cur);
        cur.clear();
      } else {
        cur += c;
      }
    }
    if (!cur.empty()) names.push_back(cur);
  } else {
    names = vars.cast<std::vector<std::string>>();
  }
  return Ring::make(names);
}

Ideal ideal_from(const RingPtr& R, py::object gens) {
  if (py::isinstance<py::str>(gens)) return Ideal::parse(R, {gens.cast<std::string>()});
  std::vector<Poly> G;
  for (auto g : gens) {
    if (py::isinstance<Poly>(g)) G.push_back(g.cast<Poly>());
    else G.emplace_back(R, py::str(g).cast<std::string>());
  }
  return Ideal(R, G);
}

std::vector<int> var_indices(const RingPtr& R, const std::vector<std::string>& vars) {
  std::vector<int> idx;
  for (auto& v : vars) {
    int i = R->index_of(v);
    if (i < 0) throw std::invalid_argument("unknown variable " + v);
    idx.push_back(i);
  }
  return idx;
}

Poly poly_from(const RingPtr& R, py::handle f) {
  if (py::isinstance<Poly>(f)) return f.cast<Poly>();
  return Poly(R, py::str(f).cast<std::string>());
}

py::object certificate_obj(const std::optional<MembershipCertificate>& C) {
  if (!C) return py::none();
  py::dict d;
  d["target"] = C->target;
  d["generators"] = C->gens;
  d["cofactors"] = C->cofactors;
  d["bounds"] = py::make_tuple(C->bound_block, C->bound_rest);
  return d;
}

CertifyOptions certify_options(long max_unknowns, int max_primes) {
  CertifyOptions o;
  o.max_unknowns = max_unknowns;
  o.max_primes = max_primes;
  return o;
}

py::dict strata_dict(const Stratification& S) {
  py::dict d;
  for (auto& [dim, L] : S.strata) d[py::int_(dim)] = L;
  return d;
}

Stratification strata_from(py::dict d, bool projective) {
  Stratification S{nullptr, projective, {}};
  for (auto item : d) {
    const int dim = item.first.cast<int>();
    auto& L = S.strata[dim];
    for (auto I : item.second) {
      L.push_back(I.cast<Ideal>());
      if (!S.ring) S.ring = L.back().ring();
    }
  }
  if (!S.ring) throw std::invalid_argument("empty stratification");
  return S;
}

LocalOptions local_options(int trials) {
  LocalOptions o;
  o.trials = trials;
  o.max_runs = std::max(8, 4 * trials);
  return o;
}

std::function<void(const std::string&)> logger(py::object log) {
  if (log.is_none()) return {};
  auto f = log.cast<std::function<void(const std::string&)>>();
  return [f](const std::string& s) { py::gil_scoped_acquire g; f(s); };
}

// A vector indexed like EulerData (strata by increasing dimension) as {dim: [values]}.
template <class T>
py::dict by_stratum(const EulerData& E, const std::vector<T>& v) {
  py::dict d;
  for (size_t i = 0; i < E.dims.size(); ++i) {
    py::int_ k(E.dims[i]);
    if (!d.contains(k)) d[k] = py::list();
    d[k].cast<py::list>().append(v[i]);
  }
  return d;
}

}  // namespace

PYBIND11_MODULE(_helmer, m) {
  m.doc() = "Helmer: Whitney stratifications of algebraic varieties (C++ core)";

  py::class_<Ring, RingPtr>(m, "Ring")
      .def(py::init([](py::object vars) { return ring_from(vars); }), py::arg("variables"),
           "Polynomial ring over QQ, e.g. Ring('x,y,z') or Ring(['x','y','z']).")
      .def_property_readonly("variables", &Ring::names)
      .def_property_readonly("nvars", &Ring::nvars)
      .def("__repr__", [](const Ring& R) {
        std::string s = "QQ[";
        for (int i = 0; i < R.nvars(); ++i) s += (i ? ", " : "") + R.names()[i];
        return s + "]";
      });

  py::class_<Poly>(m, "Poly")
      .def(py::init<RingPtr, const std::string&>())
      .def("__str__", &Poly::str)
      .def("__repr__", &Poly::str)
      .def("compose", [](const Poly& f, const std::vector<Poly>& images) { return f.compose(images); },
           py::arg("images"), "Substitute the i-th variable by images[i] (polynomials in one ring).")
      .def("__add__", &Poly::operator+)
      .def("__sub__", [](const Poly& a, const Poly& b) { return a - b; })
      .def("__mul__", &Poly::operator*)
      .def("__neg__", [](const Poly& a) { return -a; })
      .def("__eq__", &Poly::equal)
      .def_property_readonly("ring", &Poly::ring)
      .def("total_degree", &Poly::total_degree)
      .def("factor", [](const Poly& p) { return factor(p); });

  py::class_<Ideal>(m, "Ideal")
      .def(py::init([](RingPtr R, py::object gens) { return ideal_from(R, gens); }),
           py::arg("ring"), py::arg("generators"))
      .def_property_readonly("ring", &Ideal::ring)
      .def_property_readonly("gens", [](const Ideal& I) {
        std::vector<std::string> s;
        for (auto& g : I.gens()) s.push_back(g.str());
        return s;
      })
      .def("groebner_basis", [](const Ideal& I) {
        std::vector<std::string> s;
        for (auto& g : I.gb().polys) s.push_back(g.str());
        return s;
      }, "Reduced Gröbner basis (degree reverse lexicographic), as strings.")
      .def("dim", &Ideal::dim)
      .def("codim", &Ideal::codim)
      .def("is_unit", &Ideal::is_unit)
      .def("independent_set", [](const Ideal& I) {
        std::vector<std::string> s;
        for (int v : I.independent_set()) s.push_back(I.ring()->names()[v]);
        return s;
      })
      .def("contains", [](const Ideal& I, const Ideal& J) { return I.contains(J); })
      .def("contains_poly", [](const Ideal& I, const std::string& f) {
        return I.contains(Poly(I.ring(), f));
      })
      .def("__eq__", &Ideal::equals)
      .def("__add__", [](const Ideal& I, const Ideal& J) { return I + J; })
      .def("__str__", &Ideal::str)
      .def("__repr__", &Ideal::str)
      .def("__hash__", [](const Ideal& I) { return py::hash(py::str(I.key())); });

  m.def("minimal_primes", &minimal_primes, py::arg("ideal"),
        "Minimal primes over QQ (Macaulay2's `decompose`).");
  m.def("eliminate", [](const Ideal& I, const std::vector<std::string>& vars) {
    std::vector<int> idx;
    for (auto& v : vars) {
      int i = I.ring()->index_of(v);
      if (i < 0) throw std::invalid_argument("unknown variable " + v);
      idx.push_back(i);
    }
    return eliminate(I, idx);
  }, py::arg("ideal"), py::arg("variables"));
  m.def("saturate", [](const Ideal& I, const Ideal& J, const std::string& strategy) {
    return saturate(I, J, strategy);
  }, py::arg("ideal"), py::arg("by"), py::arg("strategy") = "random");
  m.def("intersect", &intersect);
  m.def("conormal", [](const Ideal& I, const std::string& sat) {
    return conormal(I, conormal_ring(I.ring()), sat);
  }, py::arg("ideal"), py::arg("saturation") = "random",
     "Conormal variety in k^n x P^(n-1) (variables v_0..v_{n-1}).");
  m.def("whitney_stratify", [](const Ideal& I, bool projective, int level,
                               const std::string& sat, py::object log,
                               const std::string& method, long polar_bound, bool minimal) {
    WhitneyOptions o;
    o.method = method;
    o.polar_bound = polar_bound;
    o.projective = projective;
    o.level = level;
    o.saturation = sat;
    if (!log.is_none()) {
      auto f = log.cast<std::function<void(const std::string&)>>();
      o.log = [f](const std::string& s) { py::gil_scoped_acquire g; f(s); };
    }
    auto S = whitney_stratify(I, o);
    if (minimal) S = min_coarsen(S, LocalOptions{}, o.log);
    return strata_dict(S);
  }, py::arg("ideal"), py::arg("projective") = false, py::arg("level") = -1,
     py::arg("saturation") = "random", py::arg("log") = py::none(),
     py::arg("method") = "conormal", py::arg("polar_bound") = 1000, py::arg("minimal") = false,
     "Whitney stratification. method='conormal' (Helmer–Mohr; default) or 'polar' "
     "(polar varieties; usually faster, randomised, generally non-minimal). "
     "minimal=True coarsens the result to the minimal Whitney stratification (min_coarsen).");
  m.def("min_coarsen", [](py::dict strata, bool projective, int trials, py::object log) {
    return strata_dict(min_coarsen(strata_from(strata, projective), local_options(trials), logger(log)));
  }, py::arg("strata"), py::arg("projective") = false, py::arg("trials") = 2,
     py::arg("log") = py::none(),
     "The minimal (coarsest) Whitney stratification refined by `strata` (a Whitney "
     "stratification, e.g. from whitney_stratify), by Teissier's criterion: a stratum is "
     "merged into the unique smallest stratum above it when that stratum's closure is "
     "smooth along it and every larger stratum has the same polar multiplicities along "
     "both (M2: minCoarsenWS). Monte Carlo; see multiplicity.");
  m.def("multiplicity", [](const Ideal& X, const Ideal& Y, int trials) {
    return multiplicity(X, Y, local_options(trials));
  }, py::arg("X"), py::arg("Y"), py::arg("trials") = 2,
     "Samuel multiplicity e_X(Y) of V(Y) along the irreducible subvariety V(X): the "
     "multiplicity of Y at a general point of X, counting the components of Y of largest "
     "dimension through X (0 if X is not in V(Y)). Homogeneous input is treated as affine "
     "cones (same multiplicities). Monte Carlo: computed at a general F_p-point for random "
     "31-bit primes p, repeated until `trials` independent runs agree.");
  m.def("contained", [](const Ideal& X, const Ideal& Y, int trials) {
    return contained(X, Y, local_options(trials));
  }, py::arg("X"), py::arg("Y"), py::arg("trials") = 2,
     "V(X) ⊆ V(Y), i.e. Y lies in the radical of X (Monte Carlo, modulo random primes). "
     "For containment of ideals use X.contains(Y).");
  m.def("in_singular_locus", [](const Ideal& X, const Ideal& Y, int trials) {
    return in_singular_locus(X, Y, local_options(trials));
  }, py::arg("X"), py::arg("Y"), py::arg("trials") = 2,
     "V(X) ⊆ Sing V(Y) for X irreducible and Y prime (e_X(Y) > 1); no singular-locus "
     "equations are computed.");
  m.def("polar_multiplicity", [](const Ideal& X, const Ideal& Z, int dim, int trials) {
    return polar_multiplicity(X, Z, dim, local_options(trials));
  }, py::arg("X"), py::arg("Z"), py::arg("dim"), py::arg("trials") = 2,
     "Entry `dim` of polar_sequence(X, Z), computed alone.");
  m.def("polar_sequence", [](const Ideal& X, const Ideal& Z, int trials) {
    return polar_sequence(X, Z, local_options(trials));
  }, py::arg("X"), py::arg("Z"), py::arg("trials") = 2,
     "Multiplicities at a general point of V(X) of the generic polar varieties of the "
     "prime Z, by dimension 0..dim Z (the last entry is e_X(Z)); 0 where X is not in the "
     "polar variety. Teissier: Whitney's conditions hold for (Z_reg, Y) at general points "
     "of Y iff this sequence is constant along Y.");
  m.def("whitney_filtration", &whitney_filtration, py::arg("ideal"), py::arg("projective") = false,
        py::arg("defer") = true, py::arg("log") = nullptr,
        "Vanishing ideals of the cumulative closed dimension filtration.");
  auto poly_in = [](py::object f, const Ideal& X) {
    if (py::isinstance<Poly>(f)) return f.cast<Poly>();
    return Poly(X.ring(), py::str(f).cast<std::string>());
  };
  m.def("le_numbers", [poly_in](py::object f, const Ideal& X, int trials) {
    return le_numbers(poly_in(f, X), X, local_options(trials));
  }, py::arg("f"), py::arg("X"), py::arg("trials") = 2,
     "Massey's Lê numbers [lambda^0, ..., lambda^s] of f at a general point of V(X) (f vanishing "
     "there), in generic coordinates; trailing zeros dropped, [] at smooth points of V(f). For an "
     "isolated singularity, [mu].");
  m.def("milnor_fibre_euler_characteristic", [poly_in](py::object f, const Ideal& X, int trials) {
    return milnor_fibre_euler_characteristic(poly_in(f, X), X, local_options(trials));
  }, py::arg("f"), py::arg("X"), py::arg("trials") = 2,
     "chi of the Milnor fibre of f at a general point of V(X): 1 + sum (-1)^(n-k) lambda^k.");
  m.def("sectional_milnor_numbers", [poly_in](py::object f, const Ideal& X, int trials) {
    return sectional_milnor_numbers(poly_in(f, X), X, local_options(trials));
  }, py::arg("f"), py::arg("X"), py::arg("trials") = 2,
     "Teissier's mu*: Milnor numbers of f on general i-planes through a general point of V(X), "
     "i = 0..n+1; -1 where not isolated.");
  auto ambient_or = [](const Ideal& X, py::object Y) {
    return Y.is_none() ? Ideal(X.ring()) : Y.cast<Ideal>();
  };
  m.def("projective_degrees", [ambient_or](const Ideal& X, py::object Y, int trials) {
    return projective_degrees(X, ambient_or(X, Y), local_options(trials));
  }, py::arg("X"), py::arg("Y") = py::none(), py::arg("trials") = 2,
     "Projective degrees [g_0, ..., g_m] (m = dim Y) of the rational map Y --> P^r given by the "
     "degree-d part of the homogeneous ideal X (d = largest generator degree; the generators "
     "themselves when they share a degree): g_i = #(Y ∩ i general hyperplanes ∩ m - i general "
     "elements of X_d) off V(X). g_m = deg Y off V(X); g_0 = deg(map) deg(image) when the map is "
     "generically finite. Y defaults to P^N. Macaulay2's Cremona lists these in reverse. Monte "
     "Carlo, like multiplicity.");
  m.def("segre_class", [ambient_or](const Ideal& X, py::object Y, int trials) {
    return segre_class(X, ambient_or(X, Y), local_options(trials));
  }, py::arg("X"), py::arg("Y") = py::none(), py::arg("trials") = 2,
     "Segre class s(X ∩ Y, Y) of homogeneous ideals, pushed forward to A_*(P^N), as degrees "
     "[s_0, ..., s_N] of its dimension-k parts (Y defaults to P^N). From projective_degrees by "
     "Fulton's blow-up formula (Aluffi, Harris–Helmer). Top-dimensional components of Y lying in "
     "X count; lower-dimensional ones do not. Macaulay2: SegreClasses' segre.");
  m.def("chern_fulton_class", [](const Ideal& X, int trials) {
    return chern_fulton_class(X, local_options(trials));
  }, py::arg("X"), py::arg("trials") = 2,
     "Chern–Fulton class c(T P^N) ∩ s(X, P^N) of the projective scheme V(X), as degrees "
     "[c_0, ..., c_N] by dimension. Equals the CSM class when V(X) is smooth.");
  m.def("hypersurface_csm_class", [](const Poly& f, int trials) {
    return hypersurface_csm_class(f, local_options(trials));
  }, py::arg("f"), py::arg("trials") = 2,
     "CSM class of the projective hypersurface V(f) (support), degrees by dimension, by Aluffi's "
     "formula from the Segre class of the singular subscheme. No stratification is computed.");
  m.def("affine_hypersurface_csm_class", [](const Poly& f, int trials) {
    return affine_hypersurface_csm_class(f, local_options(trials));
  }, py::arg("f"), py::arg("trials") = 2,
     "CSM class of the affine hypersurface V(f) ⊂ A^n in A_*(P^n), as csm_class: Aluffi's formula "
     "for the closure minus the part at infinity.");
  m.def("csm_class_inclusion_exclusion", [](const Ideal& X, bool projective, int trials) {
    return csm_class_inclusion_exclusion(X, projective, local_options(trials));
  }, py::arg("X"), py::arg("projective") = true, py::arg("trials") = 2,
     "CSM class of the support of V(X) by inclusion-exclusion over the r given generators "
     "(2^r - 1 hypersurfaces, each by Aluffi's formula).");
  m.def("projective_polar_degrees", [](const Ideal& X, int trials) {
    return projective_polar_degrees(X, local_options(trials));
  }, py::arg("X"), py::arg("trials") = 2,
     "Polar degrees [delta_0, ..., delta_d] of the projective variety V(X) (homogeneous, radical, "
     "pure dimension): delta_i = degree of the i-dimensional polar variety; delta_d = deg X; the "
     "first nonzero delta_k is the degree of the dual variety, of dimension N - 1 - k.");
  m.def("ed_degree", [](const Ideal& Z, int trials) {
    return ed_degree(Z, local_options(trials));
  }, py::arg("Z"), py::arg("trials") = 2,
     "Euclidean distance degree of V(Z) (radical, pure dimension): critical points of the squared "
     "distance to a general point on the regular locus. Homogeneous Z: the ED degree of the cone, "
     "i.e. of the projective variety.");
  m.def("ml_degree", [](const Ideal& X, int trials) {
    return ml_degree(X, local_options(trials));
  }, py::arg("X"), py::arg("trials") = 2,
     "Maximum likelihood degree of the projective variety V(X) (homogeneous, radical, pure "
     "dimension): critical points of the likelihood function for general data on the regular "
     "part off the coordinate hyperplanes and V(sum x_i).");
  auto point_of = [](const RingPtr& R, py::object pt) {
    std::vector<Poly> a;
    if (pt.is_none()) {
      for (int i = 0; i < R->nvars(); ++i) a.push_back(Poly::constant(R, 0));
    } else {
      for (auto v : pt) a.push_back(Poly(R, py::str(v).cast<std::string>()));
    }
    return a;
  };
  m.def("milnor_number", [point_of](const Poly& f, py::object point, int trials) {
    return milnor_number(f, point_of(f.ring(), point), local_options(trials));
  }, py::arg("f"), py::arg("point") = py::none(), py::arg("trials") = 2,
     "Milnor number dim O_a/(df) of f at the rational point a (default: the origin), as a local "
     "length by a doubling search on (z_i^N); 0 off the critical locus; ValueError at a "
     "non-isolated critical point. Monte Carlo over random primes.");
  m.def("tjurina_number", [point_of](const Poly& f, py::object point, int trials) {
    return tjurina_number(f, point_of(f.ring(), point), local_options(trials));
  }, py::arg("f"), py::arg("point") = py::none(), py::arg("trials") = 2,
     "Tjurina number dim O_a/(f - f(a), df) of f at the rational point a (default: the origin).");
  m.def("euler_obstruction", [](const Ideal& X, const Ideal& Z, int trials) {
    return euler_obstruction(X, Z, local_options(trials));
  }, py::arg("X"), py::arg("Z"), py::arg("trials") = 2,
     "Local Euler obstruction of V(Z) (Z prime) at a general point of V(X), by the "
     "Lê–Teissier formula from polar_sequence; 0 if X is not in V(Z).");
  m.def("global_polar_degrees", [](const Ideal& Z, int trials) {
    return global_polar_degrees(Z, local_options(trials));
  }, py::arg("Z"), py::arg("trials") = 2,
     "Degrees gamma_0..gamma_d of the global polar varieties of the affine variety V(Z) "
     "(Z radical, pure dimension d); gamma_d = deg V(Z).");
  m.def("global_euler_obstruction", [](const Ideal& Z, int trials) {
    return global_euler_obstruction(Z, local_options(trials));
  }, py::arg("Z"), py::arg("trials") = 2,
     "Seade–Tibăr–Verjovsky global Euler obstruction of the affine variety V(Z): "
     "sum (-1)^(d-i) gamma_i; chi(V(Z)) when V(Z) is smooth.");
  m.def("euler_obstruction_matrix", [](py::dict strata, bool projective, int trials, py::object log) {
    auto E = euler_obstruction_matrix(strata_from(strata, projective), local_options(trials), logger(log));
    py::list labels;
    for (size_t i = 0; i < E.dims.size(); ++i) labels.append(py::make_tuple(E.dims[i], E.strata[i]));
    return py::make_tuple(labels, E.eu);
  }, py::arg("strata"), py::arg("projective") = false, py::arg("trials") = 2, py::arg("log") = py::none(),
     "(labels, M): labels lists (dim, closure) by increasing dimension; M[s][t] is the Euler "
     "obstruction of closure t at a general point of stratum s (M2: eulerObsMatrix, transposed "
     "indexing aside).");
  m.def("cc_multiplicities", [](py::dict strata, bool projective, int trials, py::object log) {
    auto E = euler_obstruction_matrix(strata_from(strata, projective), local_options(trials), logger(log));
    return by_stratum(E, cc_multiplicities(E));
  }, py::arg("strata"), py::arg("projective") = false, py::arg("trials") = 2, py::arg("log") = py::none(),
     "Characteristic-cycle multiplicities of the constant function, {dim: [m, ...]} aligned with "
     "`strata` (M2: multCC): sum_t (-1)^(dim X - dim t) m_t Eu_(closure t) = 1.");
  m.def("chern_classes", [](py::dict strata, bool projective, int trials, py::object log) {
    auto D = chern_classes(strata_from(strata, projective), local_options(trials), logger(log));
    py::dict out;
    out["ambient"] = D.ambient;
    out["euler"] = by_stratum(D.E, D.chi);
    out["csm"] = by_stratum(D.E, D.csm);
    out["chern_mather"] = by_stratum(D.E, D.mather);
    out["sections"] = by_stratum(D.E, D.sections);
    out["cc"] = by_stratum(D.E, cc_multiplicities(D.E));
    return out;
  }, py::arg("strata"), py::arg("projective") = false, py::arg("trials") = 2, py::arg("log") = py::none(),
     "Per stratum of a Whitney stratification: 'euler' (chi of the open stratum), 'csm' and "
     "'chern_mather' ([a_0, ..., a_N]: a_k is the degree of the dimension-k part of the class in "
     "A_*(P^N); c_SM of the open stratum, c_M of its closure; affine varieties sit in A^N ⊂ P^N), "
     "'sections' (chi of the open stratum on general codimension-r linear sections), 'cc'.");
  m.def("polar_varieties", [](const Ideal& I, long bound) {
    return polar_varieties(I, jacobian_ideal(I), bound);
  }, py::arg("ideal"), py::arg("bound") = 1000,
     "Polar varieties of a prime ideal (M2: polarVars).");
  m.def("map_stratify", [](py::object F, const Ideal& X, const Ideal& Y, bool proper,
                           const std::string& strata, py::object log) {
    std::vector<Poly> Fp;
    for (auto f : F) {
      if (py::isinstance<Poly>(f)) Fp.push_back(f.cast<Poly>());
      else Fp.emplace_back(X.ring(), py::str(f).cast<std::string>());
    }
    MapOptions o;
    o.proper = proper;
    o.strata = strata;
    if (!log.is_none()) {
      auto fn = log.cast<std::function<void(const std::string&)>>();
      o.log = [fn](const std::string& s) { py::gil_scoped_acquire g; fn(s); };
    }
    auto r = map_stratify(Fp, X, Y, o);
    return py::make_tuple(strata_dict(r.source), strata_dict(r.target));
  }, py::arg("F"), py::arg("X"), py::arg("Y"), py::arg("proper") = true,
     py::arg("strata") = "all", py::arg("log") = py::none(),
     "Stratify f: X -> Y (F = components of f, as polynomials in X's ring). Returns "
     "(strata of X, strata of Y).");
  m.def("image_closure", [](py::object F, const Ideal& X, const Ideal& Y) {
    std::vector<Poly> Fp;
    for (auto f : F) {
      if (py::isinstance<Poly>(f)) Fp.push_back(f.cast<Poly>());
      else Fp.emplace_back(X.ring(), py::str(f).cast<std::string>());
    }
    return image_closure(Fp, X, Y);
  }, py::arg("F"), py::arg("X"), py::arg("Y"), "Zariski closure of f(V(X)) in V(Y).");
  m.def("critical_values", [](py::object F, const Ideal& P, const Ideal& Y) {
    std::vector<Poly> Fp;
    for (auto f : F) {
      if (py::isinstance<Poly>(f)) Fp.push_back(f.cast<Poly>());
      else Fp.emplace_back(P.ring(), py::str(f).cast<std::string>());
    }
    return critical_values(Fp, P, Y);
  }, py::arg("F"), py::arg("P"), py::arg("Y"),
     "Closure of the critical values of f = F on the smooth part of V(P) (P prime), as an "
     "ideal of Y's ring (plus Y).");
  m.def("non_proper_set", [](py::object F, const Ideal& X, const Ideal& Y) {
    std::vector<Poly> Fp;
    for (auto f : F) Fp.emplace_back(X.ring(), py::str(f).cast<std::string>());
    return non_proper_set(Fp, X, Y);
  });
  m.def("certify_membership", [](const Ideal& I, py::object target, const std::vector<std::string>& block,
                                 long max_unknowns, int max_primes) {
    return certificate_obj(certify_membership(I.gens(), poly_from(I.ring(), target),
                                              var_indices(I.ring(), block),
                                              certify_options(max_unknowns, max_primes)));
  }, py::arg("ideal"), py::arg("target"), py::arg("block") = std::vector<std::string>(),
     py::arg("max_unknowns") = 4000, py::arg("max_primes") = 64,
     "A verified certificate target = sum_j c_j g_j over the generators g_j of `ideal`, as a "
     "dict (target, generators, cofactors, bounds), or None if none was found within the "
     "limits. Cofactor terms have degree <= D_A in the `block` variables and <= D_B in the "
     "others, for a small range of (D_A, D_B). The identity is checked exactly over QQ "
     "before returning; None proves nothing.");
  m.def("verify_membership", [](py::object gens, py::object target, py::object cofactors,
                                std::optional<RingPtr> ring) {
    const bool is_ideal = py::isinstance<Ideal>(gens);
    if (!is_ideal && !ring) throw std::invalid_argument("ring is required unless generators is an Ideal");
    const RingPtr R = is_ideal ? gens.cast<const Ideal&>().ring() : *ring;
    MembershipCertificate C{poly_from(R, target), {}, {}};
    for (auto c : cofactors) C.cofactors.push_back(poly_from(R, c));
    if (is_ideal) {
      const Ideal& I = gens.cast<const Ideal&>();
      C.gens = I.gens();
      return verify(I, C);
    }
    for (auto g : gens) C.gens.push_back(poly_from(R, g));
    return verify(C);
  }, py::arg("generators"), py::arg("target"), py::arg("cofactors"), py::arg("ring") = py::none(),
     "Exact check of target == sum_j cofactors[j] * g_j over QQ. `generators` is an Ideal "
     "(then g_j are its generators, the check proves target in it, and `ring` may be "
     "omitted) or a list of polynomials in `ring`.");
  m.def("eliminate_certified", [](const Ideal& I, const std::vector<std::string>& vars,
                                  long max_unknowns, int max_primes) {
    auto E = eliminate_certified(I, var_indices(I.ring(), vars),
                                 certify_options(max_unknowns, max_primes));
    py::list certs;
    for (auto& C : E.certificates) certs.append(certificate_obj(C));
    return py::make_tuple(E.ideal, certs);
  }, py::arg("ideal"), py::arg("variables"), py::arg("max_unknowns") = 4000,
     py::arg("max_primes") = 64,
     "eliminate(ideal, variables) together with, for each generator, a verified membership "
     "certificate in `ideal` (None where none was found). A certified generator vanishes "
     "on the zero set of `ideal`. Only a nonzero certified generator bounds anything: if "
     "the elimination ideal comes back zero, both lists are empty.");
  m.def("set_seed", &set_seed);
  m.def("stats", []() {
    py::dict d;
    d["gb_calls"] = gb_stats().calls;
    d["f4_runs"] = gb_stats().f4_runs;
    d["unlucky_primes"] = gb_stats().unlucky;
    d["gb_seconds"] = gb_stats().seconds;
    d["prime_calls"] = prime_stats().calls;
    d["factor_splits"] = prime_stats().splits;
    d["z_retries"] = prime_stats().z_retries;
    return d;
  });
}
