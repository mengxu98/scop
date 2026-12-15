#ifndef SCOP_COORDINATE_INDEX_H
#define SCOP_COORDINATE_INDEX_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

namespace scop {

template <typename Coordinate>
class CoordinateIndex {
 public:
  CoordinateIndex(const std::vector<Coordinate>& data, int dims, int n)
      : data_(data), dims_(dims), ids_(n), axes_(n) {
    std::iota(ids_.begin(), ids_.end(), 0);
    build(0, n);
  }

  template <typename Limit, typename Inspect>
  void search(const Coordinate* query, Limit limit, Inspect inspect) const {
    visit(0, static_cast<int>(ids_.size()), query, limit, inspect);
  }

  const Coordinate* point(int id) const {
    return data_.data() + static_cast<std::size_t>(id) * dims_;
  }

 private:
  void build(int lo, int hi) {
    if (hi - lo <= 16) return;
    Coordinate width = -1;
    int axis = 0;
    for (int d = 0; d < dims_; ++d) {
      Coordinate min = point(ids_[lo])[d];
      Coordinate max = min;
      for (int i = lo + 1; i < hi; ++i) {
        const Coordinate v = point(ids_[i])[d];
        min = std::min(min, v);
        max = std::max(max, v);
      }
      if (max - min > width) {
        width = max - min;
        axis = d;
      }
    }

    const int mid = lo + (hi - lo) / 2;
    std::nth_element(ids_.begin() + lo, ids_.begin() + mid, ids_.begin() + hi,
                     [this, axis](int a, int b) {
                       const Coordinate x = point(a)[axis], y = point(b)[axis];
                       return x == y ? a < b : x < y;
                     });
    axes_[mid] = axis;
    build(lo, mid);
    build(mid + 1, hi);
  }

  template <typename Limit, typename Inspect>
  void visit(int lo, int hi, const Coordinate* query, Limit& limit, Inspect& inspect) const {
    if (hi - lo <= 16) {
      for (int i = lo; i < hi; ++i) inspect(ids_[i]);
      return;
    }
    const int mid = lo + (hi - lo) / 2;
    const int id = ids_[mid], axis = axes_[mid];
    const Coordinate delta = query[axis] - point(id)[axis];
    const bool left = delta < 0;
    inspect(id);
    visit(left ? lo : mid + 1, left ? mid : hi, query, limit, inspect);
    if (delta * delta <= limit()) {
      visit(left ? mid + 1 : lo, left ? hi : mid, query, limit, inspect);
    }
  }

  const std::vector<Coordinate>& data_;
  const int dims_;
  std::vector<int> ids_;
  std::vector<uint8_t> axes_;
};

}

#endif
