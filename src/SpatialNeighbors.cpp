#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "coordinate_index.h"
#include <cmath>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <algorithm>
#include <utility>
#include <vector>

using namespace Rcpp;

struct SpatialPairKey {
  SEXP s, c, sub, f, t;
  bool operator==(const SpatialPairKey& o) const noexcept {
    return s == o.s && c == o.c && sub == o.sub && f == o.f && t == o.t;
  }
};

struct SpatialPairKeyHash {
  std::size_t operator()(const SpatialPairKey& k) const noexcept {
    auto h = [](SEXP p) -> std::size_t {
      std::uintptr_t v = reinterpret_cast<std::uintptr_t>(p);
      v ^= v >> 33;
      v *= 0xff51afd7ed558ccdULL;
      v ^= v >> 33;
      return static_cast<std::size_t>(v);
    };
    std::size_t seed = h(k.s);
    seed ^= h(k.c) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
    seed ^= h(k.sub) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
    seed ^= h(k.f) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
    seed ^= h(k.t) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
    return seed;
  }
};

// [[Rcpp::export]]
DataFrame spatial_pair_count_cpp(
    const CharacterVector& sample,
    const CharacterVector& condition,
    const CharacterVector& subject,
    const CharacterVector& from,
    const CharacterVector& to) {
  const R_xlen_t n = sample.size();
  if (condition.size() != n || subject.size() != n || from.size() != n ||
      to.size() != n) {
    thisutils::log_message("spatial pair columns must have equal length", "error");
  }
  SEXP s_sexp = sample;
  SEXP c_sexp = condition;
  SEXP sub_sexp = subject;
  SEXP f_sexp = from;
  SEXP t_sexp = to;

  std::unordered_map<SpatialPairKey, int, SpatialPairKeyHash> counts;
  counts.reserve(256);
  for (R_xlen_t i = 0; i < n; ++i) {
    SEXP sv = STRING_ELT(s_sexp, i);
    SEXP cv = STRING_ELT(c_sexp, i);
    SEXP subv = STRING_ELT(sub_sexp, i);
    SEXP fv = STRING_ELT(f_sexp, i);
    SEXP tv = STRING_ELT(t_sexp, i);
    if (sv == NA_STRING || cv == NA_STRING || subv == NA_STRING ||
        fv == NA_STRING || tv == NA_STRING) {
      continue;
    }
    ++counts[SpatialPairKey{sv, cv, subv, fv, tv}];
  }
  std::vector<std::pair<SpatialPairKey, int>> items(counts.begin(), counts.end());
  std::sort(items.begin(), items.end(), [](const auto& a, const auto& b) {
    int cmp = std::strcmp(CHAR(a.first.s), CHAR(b.first.s));
    if (cmp != 0) return cmp < 0;
    cmp = std::strcmp(CHAR(a.first.c), CHAR(b.first.c));
    if (cmp != 0) return cmp < 0;
    cmp = std::strcmp(CHAR(a.first.sub), CHAR(b.first.sub));
    if (cmp != 0) return cmp < 0;
    cmp = std::strcmp(CHAR(a.first.f), CHAR(b.first.f));
    if (cmp != 0) return cmp < 0;
    return std::strcmp(CHAR(a.first.t), CHAR(b.first.t)) < 0;
  });
  const R_xlen_t size = static_cast<R_xlen_t>(items.size());
  CharacterVector sample_out(size), condition_out(size), subject_out(size),
      from_out(size), to_out(size);
  IntegerVector count_out(size);
  for (R_xlen_t i = 0; i < size; ++i) {
    SET_STRING_ELT(sample_out, i, items[i].first.s);
    SET_STRING_ELT(condition_out, i, items[i].first.c);
    SET_STRING_ELT(subject_out, i, items[i].first.sub);
    SET_STRING_ELT(from_out, i, items[i].first.f);
    SET_STRING_ELT(to_out, i, items[i].first.t);
    count_out[i] = items[i].second;
  }
  return DataFrame::create(
      _["sample"] = sample_out,
      _["condition"] = condition_out,
      _["subject"] = subject_out,
      _["from"] = from_out,
      _["to"] = to_out,
      _["count"] = count_out,
      _["stringsAsFactors"] = false
  );
}

// [[Rcpp::export]]
List spatial_knn_2d_cpp(
    const NumericVector& x,
    const NumericVector& y,
    const IntegerVector& id_rank,
    int k) {
  const int n = x.size();
  if (y.size() != n || id_rank.size() != n || n < 2 || k < 1 || k >= n) {
    thisutils::log_message("invalid inputs for spatial_knn_2d_cpp", "error");
  }
  const double* xp = REAL(x);
  const double* yp = REAL(y);
  const int* rp = INTEGER(id_rank);

  std::vector<double> coords(static_cast<std::size_t>(n) * 2);
  for (int i = 0; i < n; ++i) {
    coords[static_cast<std::size_t>(i) * 2] = xp[i];
    coords[static_cast<std::size_t>(i) * 2 + 1] = yp[i];
  }
  scop::CoordinateIndex<double> index(coords, 2, n);

  const R_xlen_t total = static_cast<R_xlen_t>(n) * static_cast<R_xlen_t>(k);
  IntegerVector from_out = Rcpp::no_init(total);
  IntegerVector to_out = Rcpp::no_init(total);
  NumericVector dist_out = Rcpp::no_init(total);
  int* fptr = INTEGER(from_out);
  int* tptr = INTEGER(to_out);
  double* dptr = REAL(dist_out);

  struct Cand {
    double d2;
    int rank;
    int id;
  };
  auto worse = [](const Cand& a, const Cand& b) {
    if (a.d2 != b.d2) return a.d2 < b.d2;
    return a.id < b.id;
  };
  auto better = [](const Cand& a, const Cand& b) {
    if (a.d2 != b.d2) return a.d2 < b.d2;
    if (a.rank != b.rank) return a.rank < b.rank;
    return a.id < b.id;
  };

  std::vector<Cand> heap;
  heap.reserve(static_cast<std::size_t>(k) + 1);

  for (int i = 0; i < n; ++i) {
    heap.clear();
    const double qx = xp[i];
    const double qy = yp[i];
    const double q[2] = {qx, qy};
    double lim = R_PosInf;
    const auto limit = [&]() -> double {
      return std::isfinite(lim) ? (lim * (1.0 + 1e-12) + 1e-30) : lim;
    };
    const auto inspect = [&](int j) {
      if (j == i) return;
      const double dx = qx - xp[j];
      const double dy = qy - yp[j];
      const double d2 = dx * dx + dy * dy;
      if (static_cast<int>(heap.size()) < k) {
        heap.push_back(Cand{d2, rp[j], j});
        std::push_heap(heap.begin(), heap.end(), worse);
        if (static_cast<int>(heap.size()) == k) {
          lim = heap.front().d2;
        }
      } else if (d2 < heap.front().d2 ||
                 (d2 == heap.front().d2 && j < heap.front().id)) {
        std::pop_heap(heap.begin(), heap.end(), worse);
        heap.back() = Cand{d2, rp[j], j};
        std::push_heap(heap.begin(), heap.end(), worse);
        lim = heap.front().d2;
      }
    };
    index.search(q, limit, inspect);
    std::sort(heap.begin(), heap.end(), better);
    const R_xlen_t base = static_cast<R_xlen_t>(i) * static_cast<R_xlen_t>(k);
    for (int m = 0; m < k; ++m) {
      fptr[base + m] = i + 1;
      tptr[base + m] = heap[m].id + 1;
      dptr[base + m] = std::sqrt(heap[m].d2);
    }
  }

  return List::create(
      _["from"] = from_out,
      _["to"] = to_out,
      _["distance"] = dist_out
  );
}
