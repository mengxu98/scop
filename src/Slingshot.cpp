#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

#if defined(__linux__) && defined(__x86_64__) && defined(__GLIBCXX__) && !defined(__FAST_MATH__) && !defined(__FMA__)
#define SCOP_SLING_EXACT_PROJECT
#endif

using namespace Rcpp;

#ifdef SCOP_SLING_EXACT_PROJECT
struct CurveSegment {
  double x, y, dx, dy, length;
  int index;
};
struct CurveBox {
  double lx, ly, hx, hy;
  int from, to, next;
};

static bool curve_point_finite(double x) {
  return std::isfinite(x) && std::abs(x) <= 1e100;
}

static double box_distance(double x, double lo, double hi) {
  return x < lo ? lo - x : (x > hi ? x - hi : 0.0);
}

#endif

// [[Rcpp::export(rng = false)]]
SEXP slingshot_project_cpp(const NumericMatrix& x, const NumericMatrix& curve, double stretch) {
#ifdef SCOP_SLING_EXACT_PROJECT
  const int n = x.nrow(), npoints = curve.nrow();
  const int nseg = npoints - 1, stride = 8;
  if (n < 1 || nseg < stride || x.ncol() != 2 || curve.ncol() != 2 ||
      !std::isfinite(stretch) || stretch < 0.0 || stretch > 2.0) return R_NilValue;
  if (!std::all_of(x.begin(), x.end(), curve_point_finite) ||
      !std::all_of(curve.begin(), curve.end(), curve_point_finite)) return R_NilValue;

  std::vector<std::array<double, 2>> coords(npoints);
  for (int i = 0; i < npoints; ++i) coords[i] = {curve(i, 0), curve(i, 1)};
  if (stretch > 0.0) {
    for (int k = 0; k < 2; ++k) {
      coords[0][k] += stretch * (coords[0][k] - coords[1][k]);
      coords[nseg][k] += stretch * (coords[nseg][k] - coords[nseg-1][k]);
    }
  }

  std::vector<CurveSegment> segments;
  segments.reserve(nseg);
  for (int j = 0; j < nseg; ++j) {
    const auto a = coords[j], b = coords[j+1];
    const double dx = b[0] - a[0], dy = b[1] - a[1];
    const double length = dx*dx + dy*dy;
    if (length > 0.0) segments.push_back({a[0], a[1], dx, dy, length, j});
    else if (dx != 0.0 || dy != 0.0) return R_NilValue;
  }
  if (segments.empty()) return R_NilValue;
  const int nvalid = segments.size();
  const bool tree = nvalid >= 256;
  std::vector<CurveBox> boxes;
  auto build = [&](auto&& self, int from, int to) -> CurveBox {
    const int id = boxes.size();
    boxes.push_back({R_PosInf,R_PosInf,R_NegInf,R_NegInf,from,to,0});
    CurveBox b = boxes[id];
    if (to - from <= stride) {
      for (int j = from; j < to; ++j) {
        const auto& s = segments[j];
        const double endx = s.x + s.dx, endy = s.y + s.dy;
        b.lx = std::min(b.lx,std::min(s.x,endx));
        b.hx = std::max(b.hx,std::max(s.x,endx));
        b.ly = std::min(b.ly,std::min(s.y,endy));
        b.hy = std::max(b.hy,std::max(s.y,endy));
      }
    } else {
      const int middle = from + (to-from)/2;
      const auto left = self(self,from,middle);
      const auto right = self(self,middle,to);
      b.lx = std::min(left.lx,right.lx); b.hx = std::max(left.hx,right.hx);
      b.ly = std::min(left.ly,right.ly); b.hy = std::max(left.hy,right.hy);
    }
    b.next = boxes.size();
    boxes[id] = b;
    return b;
  };
  if (tree) build(build,0,nvalid);
  else for (int j = 0; j < nvalid; j+=stride) build(build,j,std::min(nvalid,j+stride));
  NumericMatrix projected(no_init_matrix(n,2));
  NumericVector residual(no_init(n)), parameter(no_init(n));
  std::vector<std::pair<int,double>> sort_keys(n);
  const double* points_x = x.begin();
  const double* points_y = points_x + n;
  double* fitted_x = projected.begin();
  double* fitted_y = fitted_x + n;

  for (int i = 0; i < n; ++i) {
    const double px = points_x[i], py = points_y[i];
    double best = R_PosInf, out_x = 0, out_y = 0, pos = 0;
    int winner = nseg;
    auto distance = [&](const CurveBox& box) {
      const double dx = box_distance(px, box.lx, box.hx), dy = box_distance(py, box.ly, box.hy);
      return dx*dx + dy*dy;
    };
    auto search = [&](const CurveBox& box) {
      for (int j = box.from; j < box.to; ++j) {
        const auto& s = segments[j];
        double t = ((0.0 + s.dx*(px - s.x)) + s.dy*(py - s.y))/s.length;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        const double fx = s.x+t*s.dx, fy = s.y+t*s.dy;
        const double rx = fx-px, ry = fy-py;
        const double dist = rx*rx+ry*ry;
        if (dist < best || (dist == best && s.index < winner)) {
          best = dist;
          winner = s.index;
          pos = s.index + 0.1 + 0.9 * t;
          out_x = fx;
          out_y = fy;
        }
      }
    };
    if (tree) {
      struct QueueNode { int index; double bound; };
      std::array<QueueNode,64> pending;
      int occupied = 1;
      pending[0] = {0,distance(boxes.front())};
      while (occupied > 0) {
        const auto current = pending[--occupied];
        const auto& box = boxes[current.index];
        if (current.bound > best ||
            (current.bound == best && segments[box.from].index >= winner)) continue;
        if (box.to - box.from <= stride) { search(box); continue; }
        const int left = current.index + 1, right = boxes[left].next;
        const double left_distance = distance(boxes[left]), right_distance = distance(boxes[right]);
        if (left_distance <= right_distance) {
          pending[occupied++] = {right,right_distance};
          pending[occupied++] = {left,left_distance};
        } else {
          pending[occupied++] = {left,left_distance};
          pending[occupied++] = {right,right_distance};
        }
      }
    } else {
      for (const auto& box : boxes) {
        if (distance(box) < best) search(box);
      }
    }
    fitted_x[i] = out_x;
    fitted_y[i] = out_y;
    sort_keys[i] = std::make_pair(i,pos);
    residual[i] = best;
  }
  std::sort(sort_keys.begin(),sort_keys.end(),
            [](const auto& a,const auto& b){return a.second < b.second;});
  IntegerVector ordering(no_init(n));
  int previous = sort_keys.front().first;
  parameter[previous] = 0.0;
  ordering[0] = previous + 1;
  for (int k = 1; k < n; ++k) {
    const int current = sort_keys[k].first;
    const double dx = fitted_x[current] - fitted_x[previous];
    const double dy = fitted_y[current] - fitted_y[previous];
    parameter[current] = parameter[previous] + std::sqrt(dx*dx + dy*dy);
    ordering[k] = current + 1;
    previous = current;
  }
  projected.attr("dimnames") = List::create(rownames(x), colnames(x));
  parameter.attr("names") = rownames(x);
  residual.attr("names") = rownames(x);
  const double total = sum(residual);
  List out = List::create(_["s"] = projected, _["ord"] = ordering,
    _["lambda"] = parameter, _["dist_ind"] = residual, _["dist"] = total);
  out.attr("class") = "principal_curve";
  return out;
#else
  return R_NilValue;
#endif
}

// [[Rcpp::export]]
SEXP slingshot_spline_bins_cpp(Rcpp::NumericVector y, Rcpp::NumericVector w,
                               Rcpp::IntegerVector bin, int bins) {
#ifdef SCOP_SLING_EXACT_PROJECT
  if (std::numeric_limits<long double>::digits != 64) return R_NilValue;
  const R_xlen_t n = y.size();
  const bool unit = w.size() == 1;
  if (bin.size() != n || (!unit && w.size() != n) || bins < 1) return R_NilValue;
  std::vector<long double> sw(bins), swy(bins), swyy(bins);
  for (R_xlen_t i=0; i<n; ++i) {
    int b = bin[i];
    if (b < 1 || b > bins) return R_NilValue;
    --b;
    const double yi = y[i], wi = unit ? 1.0 : w[i];
    const double s2 = yi * yi;
    const double a = wi * yi, c = wi * s2;
    if (!std::isfinite(wi) || !std::isfinite(a) || !std::isfinite(c)) return R_NilValue;
    sw[b] += wi;
    swy[b] += a;
    swyy[b] += c;
  }
  Rcpp::NumericMatrix out(bins, 3);
  for (int b=0;b<bins;++b) {
    out(b,0)=static_cast<double>(sw[b]);
    out(b,1)=static_cast<double>(swy[b]);
    out(b,2)=static_cast<double>(swyy[b]);
  }
  return out;
#else
  return R_NilValue;
#endif
}
