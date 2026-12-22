#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <array>
#include <cmath>
#include <cstring>
#include <numeric>
#include <utility>
#include <vector>

using Rcpp::NumericMatrix;
using Rcpp::NumericVector;

namespace {
struct Amounts {
  double u;
  double s;
};
Amounts solve(double time, double a, double b, double g, Amounts start) {
  const double ub = std::exp(-b * time), sg = std::exp(-g * time);
  const double coeff = (a - start.u * b) * (g != b ? 1.0 / (g - b) : std::numeric_limits<double>::quiet_NaN());
  return {
    start.u * ub + (a / b) * (1.0 - ub),
    start.s * sg + (a / g) * (1.0 - sg) + coeff * (sg - ub)
  };
}
double sq(double x) { return x * x; }
double sign(double x) { return (x > 0) - (x < 0); }

struct Connections {
  std::vector<int> col, ptr;
  std::vector<double> weight;
  bool active;
  Connections(Rcpp::Nullable<Rcpp::S4> connection, int size) : active(connection.isNotNull()) {
    if (!active) return;
    Rcpp::S4 w(connection.get());
    const Rcpp::IntegerVector dims = w.slot("Dim"), csc_row = w.slot("i"), csc_ptr = w.slot("p");
    const NumericVector csc_weight = w.slot("x");
    if (dims[0] != size || dims[1] != size || csc_ptr.size() != size + 1)
      thisutils::log_message("Neighbor dimensions do not match expression", "error");
    ptr.assign(size + 1, 0);
    col.resize(csc_row.size());
    weight.resize(csc_row.size());
    for (int r : csc_row) ++ptr[r + 1];
    std::partial_sum(ptr.begin(), ptr.end(), ptr.begin());
    std::vector<int> cursor(ptr);
    for (int j = 0; j + 1 < csc_ptr.size(); ++j) {
      for (int i = csc_ptr[j]; i < csc_ptr[j + 1]; ++i) {
        const int at = cursor[csc_row[i]]++;
        col[at] = j;
        weight[at] = static_cast<double>(static_cast<float>(csc_weight[i]));
      }
    }
  }
  void apply(const std::vector<double>& x, std::vector<double>& y) const {
    for (int r = 0; r < static_cast<int>(y.size()); ++r) {
      double value = 0.0;
      for (int i = ptr[r]; i < ptr[r + 1]; ++i)
        value += weight[i] * x[col[i]];
      y[r] = value;
    }
  }
  void apply_pair(const std::vector<double>& x0, const std::vector<double>& x1,
                  std::vector<double>& y0, std::vector<double>& y1) const {
    for (int r = 0; r < static_cast<int>(y0.size()); ++r) {
      double v0 = 0.0, v1 = 0.0;
      for (int i = ptr[r]; i < ptr[r + 1]; ++i) {
        const int j = col[i];
        const double w = weight[i];
        v0 += w * x0[j];
        v1 += w * x1[j];
      }
      y0[r] = v0;
      y1[r] = v1;
    }
  }
};
}

static Rcpp::List dynamics_posterior(
    const NumericMatrix& ms, const NumericMatrix& mu,
    const NumericMatrix& tau, const NumericMatrix& tau_off,
    const NumericMatrix& parameters,
    Rcpp::Nullable<Rcpp::S4> connection = R_NilValue) {
  const int size = ms.nrow(), genes = ms.ncol();
  for (auto matrix : {mu, tau, tau_off})
    if (matrix.nrow() != size || matrix.ncol() != genes)
      thisutils::log_message("Expression and fitted times must have the same shape", "error");
  if (parameters.nrow() != genes || parameters.ncol() != 7 || size == 0 || genes == 0)
    thisutils::log_message("Fitted parameters or neighbor dimensions do not match expression", "error");
  const Connections w(connection, size);
  NumericMatrix spliced(size, genes), unspliced(size, genes);
  std::array<std::vector<double>, 4> distances;
  for (auto& d : distances) d.resize(size);
  std::vector<double> active_time(size), aggregate(size);
  std::vector<Amounts> induction(size), repression(size);
  std::vector<int> phase(size);
  for (int j = 0; j < genes; ++j) {
    const double a = parameters(j, 0), b = parameters(j, 1), g = parameters(j, 2);
    const double scale = parameters(j, 3), sw = parameters(j, 4);
    const double sig_u = parameters(j, 5) / scale, sig_s = parameters(j, 6);
    const Amounts zero{0,0}, switch_amount = solve(sw, a, b, g, zero);
    double selected_sum = 0.0, signed_radius_sum = 0.0;
    for (int i = 0; i < size; ++i) {
      const Amounts obs{mu(i,j) / scale, ms(i,j)};
      induction[i] = solve(tau(i,j), a, b, g, zero);
      repression[i] = solve(tau_off(i,j), 0, b, g, switch_amount);
      const double delta_on = (obs.s - induction[i].s) / sig_s;
      const double delta_off = (obs.s - repression[i].s) / sig_s;
      distances[0][i] = sq((obs.u - repression[i].u) / sig_u) + sq(delta_off);
      distances[1][i] = sq((obs.u - induction[i].u) / sig_u) + sq(delta_on);
      distances[2][i] = sq(obs.u / sig_u) + sq(obs.s / sig_s);
      distances[3][i] = sq((obs.u - a / b) / sig_u) + sq((obs.s - a / g) / sig_s);
      const int best = distances[1][i] < distances[0][i] ? 1 : 0;
      selected_sum += distances[best][i];
      signed_radius_sum += sign(best ? delta_on : delta_off) * std::sqrt(distances[best][i]);
    }
    const double var = selected_sum / size - sq(signed_radius_sum / size);
    if (w.active)
      for (auto& d : distances) { w.apply(d, aggregate); std::swap(d, aggregate); }
    const double norm = 1 / (2 * std::acos(-1.0) * std::sqrt(var));
    for (int i = 0; i < size; ++i) {
      double top = norm * std::exp(-0.5 * (distances[0][i] / var));
      phase[i] = 0;
      for (int k = 1; k < 5; ++k) {
        if (genes == 1 && (k == 2 || k == 3)) continue;
        const double p = k < 4 ? norm * std::exp(-0.5 * (distances[k][i] / var)) : (genes == 1 ? .01 : 1e-6);
        if ((!std::isnan(top) && std::isnan(p)) || p > top) {
          top = p;
          phase[i] = k;
        }
      }
      active_time[i] = phase[i] == 0 ? tau_off(i,j) + sw : phase[i] == 1 ? tau(i,j) : 0;
    }
    if (w.active) w.apply(active_time, aggregate);
    for (int i = 0; i < size; ++i) {
      const bool on = phase[i] < 2 && (w.active ? aggregate[i] < sw : phase[i] == 1);
      const bool off = phase[i] < 2 && !on;
      Amounts point{0,0};
      if (on) point = w.active ? solve(aggregate[i], a, b, g, zero) : induction[i];
      if (off) point = w.active ? solve(aggregate[i] - sw, 0, b, g, switch_amount) : repression[i];
      spliced(i,j) = std::max(point.u * b - point.s * g, -ms(i,j));
      unspliced(i,j) = std::max(((on ? a : 0) - b * point.u) * scale, -mu(i,j));
    }
  }
  return Rcpp::List::create(Rcpp::_["spliced"] = spliced, Rcpp::_["unspliced"] = unspliced);
}

namespace {
double clipped_time(Amounts x, Amounts start, double a, double b, double g) {
  const double u_inf = a / b;
  const double gamma_below_beta = g < b;
  double q;
  if (gamma_below_beta) {
    const double z = b / (g - b), base = a / g - z * u_inf;
    q = (x.s - z * x.u - base) / (start.s - z * start.u - base);
  } else {
    q = (x.u - u_inf) / (start.u - u_inf);
  }
  if (std::isnan(q)) return q;
  return -std::log(std::clamp(q, 1e-6, 1.0 - 1e-6)) / (gamma_below_beta ? g : b);
}

double linear_percentile(std::vector<double> v, double q) {
  const double index = (v.size() - 1) * q;
  const std::size_t lo = std::floor(index), hi = std::ceil(index);
  double low, high;
  if (std::all_of(v.begin(), v.end(), [](double x) {
    return std::isfinite(x) && (x != 0 || !std::signbit(x));
  })) {
    std::nth_element(v.begin(), v.begin() + lo, v.end());
    low = v[lo];
    high = lo == hi ? low : *std::min_element(v.begin() + hi, v.end());
  } else {
    std::sort(v.begin(), v.end());
    low = v[lo];
    high = v[hi];
  }
  const double gap = high - low, mix = index - lo;
  return mix < 0.5 ? low + gap * mix : high - gap * (1 - mix);
}

using GapList = std::vector<Amounts>;
GapList time_gaps(const std::vector<double>& times, const std::vector<int>& subset) {
  std::vector<double> v;
  v.reserve(subset.size());
  for (int i : subset) v.push_back(times[i]);
  std::sort(v.begin(), v.end());
  GapList gaps;
  double last = 0;
  for (double x : v) { gaps.push_back({x, x-last}); last = x; }
  return gaps;
}

bool constrain_gaps(std::vector<double>& on, std::vector<double>& off,
                   const std::vector<int>& on_idx, const std::vector<int>& off_idx) {
  auto on_gaps = time_gaps(on, on_idx), off_gaps = time_gaps(off, off_idx);
  std::vector<double> pooled;
  for (auto p : on_gaps) pooled.push_back(p.s);
  for (auto p : off_gaps) pooled.push_back(p.s);
  const double limit = 3.0 * linear_percentile(std::move(pooled), .995);
  bool changed = false;
  auto clamp = [&](std::vector<double>& t, const std::vector<int>& idx, GapList& gaps) {
    double gate = -std::numeric_limits<double>::infinity();
    size_t active = 0;
    for (auto p : gaps) {
      if (p.u > gate) gate = p.u;
      if (p.s > limit) gaps[active++] = {gate, p.s};
    }
    gaps.resize(active);
    for (int j : idx) {
      const double original = t[j];
      for (auto p : gaps) {
        if (p.u > original) break;
        t[j] -= p.s;
        changed = true;
      }
    }
  };
  clamp(on, on_idx, on_gaps);
  clamp(off, off_idx, off_gaps);
  return changed;
}
}

struct SolveCache {
  double b, g, u0, s0, a_over_b, a_over_g, coeff;
  static SolveCache make(double a, double b, double g, Amounts start) {
    const double inv_gb = (g != b) ? (1.0 / (g - b)) : std::numeric_limits<double>::quiet_NaN();
    return {b, g, start.u, start.s, a / b, a / g, (a - start.u * b) * inv_gb};
  }
  inline Amounts at(double time) const {
    if (time == 0.0) return {u0, s0};
    const double ub = std::exp(-b * time);
    const double sg = std::exp(-g * time);
    return {
      u0 * ub + a_over_b * (1.0 - ub),
      s0 * sg + a_over_g * (1.0 - sg) + coeff * (sg - ub)
    };
  }
};

struct DynParam {
  std::array<double, 7> v;
  double& operator[](int i) { return v[i]; }
  double operator[](int i) const { return v[i]; }
  bool operator==(const DynParam& o) const {
    return std::memcmp(v.data(), o.v.data(), sizeof(v)) == 0;
  }
};

struct DynAssignResult {
  std::vector<double> t;
  std::vector<double> on;
  std::vector<double> off;
  std::vector<int> phase;
};

struct DynWorkspace {
  std::vector<double> smoothed0, smoothed1;
  std::array<std::vector<double>, 4> d;
  std::vector<Amounts> pred_on, pred_off;
  std::vector<int> on_ids, off_ids;
  // Gene-invariant precomputed w * d[2] (since su_raw=p[5] and ss=p[6] are fixed per gene)
  std::vector<double> d2_base;
  std::vector<double> w_d2_base;
  bool d2_ready = false;

  void prepare(int n) {
    if (static_cast<int>(smoothed0.size()) != n) {
      smoothed0.resize(n);
      smoothed1.resize(n);
      for (auto& v : d) v.resize(n);
      pred_on.resize(n);
      pred_off.resize(n);
      d2_base.resize(n);
      w_d2_base.resize(n);
    }
    on_ids.reserve(n);
    off_ids.reserve(n);
    d2_ready = false;
  }
};

static void dynamics_assign_core(
    const double* ms_ptr,
    const double* mu_ptr,
    int n,
    const DynParam& p,
    const Connections& w,
    bool projection,
    DynWorkspace& ws,
    DynAssignResult& out) {
  const double a = p[0], b = p[1], g = p[2], scale = p[3], sw = p[4];
  const double inv_scale = 1.0 / scale;
  const double su = p[5] * inv_scale, ss = p[6];
  const double inv_su = 1.0 / su, inv_ss = 1.0 / ss;
  const Amounts zero{0, 0};
  const SolveCache sc_on = SolveCache::make(a, b, g, zero);
  const Amounts sw_point = sc_on.at(sw);
  const SolveCache sc_off = SolveCache::make(0.0, b, g, sw_point);
  const Amounts inf{a / b, a / g};

  out.on.resize(n);
  out.off.resize(n);
  out.t.resize(n);
  out.phase.resize(n);
  double* on = out.on.data();
  double* off = out.off.data();

  // Hoist clipped_time invariants
  const bool gb = g < b;
  const double inv_rate = 1.0 / (gb ? g : b);
  const double z_gb = gb ? (b / (g - b)) : 0.0;
  const double u_inf_on = a / b;
  const double base_on = gb ? (a / g - z_gb * u_inf_on) : 0.0;
  const double inv_den_on = gb ? (1.0 / (-base_on)) : (1.0 / (-u_inf_on));
  const double inv_den_off = gb ? (1.0 / (sw_point.s - z_gb * sw_point.u)) : (1.0 / sw_point.u);

  auto fast_ct_on = [&](double xu, double xs) -> double {
    const double q = gb ? ((xs - z_gb * xu - base_on) * inv_den_on) : ((xu - u_inf_on) * inv_den_on);
    if (std::isnan(q)) return q;
    return -std::log(std::clamp(q, 1e-6, 1.0 - 1e-6)) * inv_rate;
  };
  auto fast_ct_off = [&](double xu, double xs) -> double {
    const double q = gb ? ((xs - z_gb * xu) * inv_den_off) : (xu * inv_den_off);
    if (std::isnan(q)) return q;
    return -std::log(std::clamp(q, 1e-6, 1.0 - 1e-6)) * inv_rate;
  };

  double last_off = 0.0;
  for (int i = 0; i < n; ++i) {
    const double xu = mu_ptr[i] * inv_scale;
    const double xs = ms_ptr[i];
    on[i] = std::min(std::max(fast_ct_on(xu, xs), 0.0), sw);
    const double fo = fast_ct_off(xu, xs);
    off[i] = fo;
    if (xs > 0.0 && fo > last_off) last_off = fo;
  }
  for (int i = 0; i < n; ++i) {
    const double t_i = off[i];
    off[i] = t_i < 0.0 ? 0.0 : (t_i > last_off ? last_off : t_i);
  }

  if (projection && b < g) {
    double first = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i)
      if (ms_ptr[i] > 0.0) first = std::min(first, mu_ptr[i] * inv_scale);
    const double last = clipped_time({first, 0.0}, sw_point, 0.0, b, b);
    const int knots = std::clamp(n / 5, 200, 500);
    std::vector<Amounts> growing(knots), falling(knots - 1);
    std::vector<double> times(knots), times_off(knots - 1);
    for (int k = 0; k < knots; ++k) {
      const double tk = k == knots - 1 ? sw : k * (sw / (knots - 1));
      times[k] = tk;
      growing[k] = sc_on.at(tk);
      if (k > 0) {
        const double uk = k == knots - 1 ? last : k * (last / (knots - 1));
        times_off[k - 1] = uk;
        falling[k - 1] = sc_off.at(uk);
      }
    }
    auto curve_index = [](const std::vector<Amounts>& curve) {
      std::vector<int> index(curve.size());
      std::iota(index.begin(), index.end(), 0);
      if (!std::all_of(curve.begin(), curve.end(), [](Amounts pt) {
        return std::isfinite(pt.u) && std::isfinite(pt.s);
      })) {
        index.clear();
      } else {
        std::sort(index.begin(), index.end(), [&](int i, int j) {
          return curve[i].u < curve[j].u;
        });
      }
      return index;
    };
    const auto grow_index = curve_index(growing), fall_index = curve_index(falling);
    auto nearest = [&](Amounts x, const std::vector<Amounts>& curve, const std::vector<double>& time,
                       const std::vector<int>& index) {
      int argmin = 0;
      double best = sq(curve[0].u - x.u) + sq(curve[0].s - x.s);
      if (index.empty() || !std::isfinite(x.u) || !std::isfinite(x.s) || !std::isfinite(best)) {
        for (int k = 1; k < static_cast<int>(curve.size()); ++k) {
          const double loss = sq(curve[k].u - x.u) + sq(curve[k].s - x.s);
          if (loss < best) { best = loss; argmin = k; }
        }
      } else {
        auto split = std::lower_bound(index.begin(), index.end(), x.u,
          [&](int k, double u) { return curve[k].u < u; });
        auto consider = [&](int k) {
          const double loss = sq(curve[k].u - x.u) + sq(curve[k].s - x.s);
          if (loss < best || (loss == best && k < argmin)) { best = loss; argmin = k; }
        };
        for (auto q = split; q != index.end(); ++q) {
          if (sq(curve[*q].u - x.u) > best) break;
          consider(*q);
        }
        for (auto q = split; q != index.begin();) {
          --q;
          if (sq(curve[*q].u - x.u) > best) break;
          consider(*q);
        }
      }
      return time[argmin];
    };
    for (int i = 0; i < n; ++i) {
      const Amounts x{mu_ptr[i] * inv_scale, ms_ptr[i]};
      on[i] = nearest(x, growing, times, grow_index);
      off[i] = nearest(x, falling, times_off, fall_index);
    }
  }

  const Amounts on_at_sw = sw_point;
  const Amounts off_at_last = sc_off.at(last_off);
  auto fill_distances = [&]() {
    double* d0 = ws.d[0].data();
    double* d1 = ws.d[1].data();
    Amounts* pon = ws.pred_on.data();
    Amounts* poff = ws.pred_off.data();
    for (int i = 0; i < n; ++i) {
      const double xu = mu_ptr[i] * inv_scale;
      const double xs = ms_ptr[i];
      const double ti_off = off[i];
      const double ti_on = on[i];
      const Amounts pf = (ti_off == 0.0) ? sw_point : (ti_off == last_off ? off_at_last : sc_off.at(ti_off));
      const Amounts pn = (ti_on == 0.0) ? zero : (ti_on == sw ? on_at_sw : sc_on.at(ti_on));
      poff[i] = pf;
      pon[i] = pn;
      d0[i] = sq((xu - pf.u) * inv_su) + sq((xs - pf.s) * inv_ss);
      d1[i] = sq((xu - pn.u) * inv_su) + sq((xs - pn.s) * inv_ss);
    }
  };
  auto smooth01 = [&]() {
    if (!w.active) return;
    w.apply_pair(ws.d[0], ws.d[1], ws.smoothed0, ws.smoothed1);
    std::swap(ws.d[0], ws.smoothed0);
    std::swap(ws.d[1], ws.smoothed1);
  };

  fill_distances();
  smooth01();
  ws.on_ids.clear();
  ws.off_ids.clear();
  for (int i = 0; i < n; ++i) {
    (ws.d[1][i] < ws.d[0][i] ? ws.on_ids : ws.off_ids).push_back(i);
  }
  if (constrain_gaps(out.on, out.off, ws.on_ids, ws.off_ids)) {
    fill_distances();
    smooth01();
  }

  // Gene-invariant d[2] = (mu/p[5])^2 + (ms/p[6])^2 and its smoothed w*d[2]
  if (!ws.d2_ready) {
    const double inv_p5 = 1.0 / p[5];
    for (int i = 0; i < n; ++i) {
      ws.d2_base[i] = sq(mu_ptr[i] * inv_p5) + sq(ms_ptr[i] * inv_ss);
    }
    if (w.active) {
      w.apply(ws.d2_base, ws.w_d2_base);
    } else {
      ws.w_d2_base = ws.d2_base;
    }
    ws.d2_ready = true;
  }
  double* d3 = ws.d[3].data();
  for (int i = 0; i < n; ++i) {
    const double xu = mu_ptr[i] * inv_scale;
    const double xs = ms_ptr[i];
    d3[i] = sq((xu - inf.u) * inv_su) + sq((xs - inf.s) * inv_ss);
  }
  if (w.active) {
    w.apply(ws.d[3], ws.smoothed1);
    std::swap(ws.d[3], ws.smoothed1);
  }

  const double* d0p = ws.d[0].data();
  const double* d1p = ws.d[1].data();
  const double* d2p = ws.w_d2_base.data();
  const double* d3p = ws.d[3].data();
  double* t_out = out.t.data();
  int* ph_out = out.phase.data();
  for (int i = 0; i < n; ++i) {
    int best = 0;
    double bv = d0p[i];
    if (d1p[i] < bv) { bv = d1p[i]; best = 1; }
    if (d2p[i] < bv) { bv = d2p[i]; best = 2; }
    if (d3p[i] < bv) { best = 3; }
    ph_out[i] = (best == 1 || best == 2);
    const double tau_i = best == 1 ? on[i] : 0.0;
    t_out[i] = ph_out[i] ? tau_i : sw + (best == 0 ? off[i] : 0.0);
  }
}

static double dynamics_mse_core(
    const double* ms_ptr,
    const double* mu_ptr,
    int n,
    const DynParam& p,
    double initial_ratio,
    Amounts limits,
    const Connections& connection,
    bool projection,
    const std::vector<double>* fixed_time,
    DynWorkspace& ws,
    DynAssignResult& tmp_assign) {
  const double* time_ptr = nullptr;
  bool reuse_preds = false;
  if (fixed_time != nullptr) {
    time_ptr = fixed_time->data();
  } else {
    dynamics_assign_core(ms_ptr, mu_ptr, n, p, connection, projection, ws, tmp_assign);
    time_ptr = tmp_assign.t.data();
    reuse_preds = true;
  }
  const double a = p[0], b = p[1], g = p[2], scale = p[3], sw = p[4];
  const double inv_scale = 1.0 / scale;
  const double inv_su_scaled = scale / p[5];
  const double inv_ss = 1.0 / p[6];
  const Amounts zero{0, 0};
  const SolveCache sc_on = SolveCache::make(a, b, g, zero);
  const Amounts sw_point = sc_on.at(sw);
  const SolveCache sc_off = SolveCache::make(0.0, b, g, sw_point);
  const bool has_ratio = std::isfinite(initial_ratio);
  const double ratio_diff = has_ratio ? (g / b - initial_ratio) * inv_ss : 0.0;

  double total = 0.0;
  int count = 0;
  for (int i = 0; i < n; ++i) {
    const double msi = ms_ptr[i];
    const double mui = mu_ptr[i];
    if (msi <= 0.0 || mui <= 0.0 || msi > limits.s || mui > limits.u) continue;
    const double ti = time_ptr[i];
    Amounts pred;
    if (reuse_preds) {
      if (ti == 0.0) {
        pred = zero;
      } else if (ti == sw) {
        pred = sw_point;
      } else if (ti < sw) {
        pred = (ti == tmp_assign.on[i]) ? ws.pred_on[i] : sc_on.at(ti);
      } else {
        const double toff = ti - sw;
        pred = (toff == tmp_assign.off[i]) ? ws.pred_off[i] : sc_off.at(toff);
      }
    } else {
      pred = ti < sw ? sc_on.at(ti) : sc_off.at(ti - sw);
    }
    total += sq((pred.u - mui * inv_scale) * inv_su_scaled) + sq((pred.s - msi) * inv_ss)
           + (has_ratio ? sq(ratio_diff * msi) : 0.0);
    ++count;
  }
  return total / count;
}

namespace {
double mean(const std::vector<double>& x) {
  return std::accumulate(x.begin(),x.end(),0.0)/x.size();
}
double sd(const std::vector<double>& x, int correction=0) {
  const double mu = mean(x);
  double ss = 0;
  for (double a : x) ss += sq(a-mu);
  return std::sqrt(ss/(x.size()-correction));
}
struct ModePeak { double p; double high; };
ModePeak high_mode(const std::vector<double>& x) {
  constexpr int n = 30;
  const double from = *std::min_element(x.begin(),x.end());
  const double percentile = linear_percentile(x,.999);
  const double to = percentile<=from ? percentile : *std::max_element(x.begin(),x.end());
  const double bandwidth = sd(x,1)*std::pow(static_cast<double>(x.size()),-0.2);
  if (!(bandwidth>0)) return {1,0};
  std::array<double,n> grid{}, density{};
  const double inv_bw = 1.0 / bandwidth;
  const double norm_c = 1.0 / (x.size() * bandwidth * std::sqrt(2.0 * std::acos(-1.0)));
  for (int i = 0; i < n; ++i) {
    const double gi = i == n - 1 ? to : from + i * ((to - from) / (n - 1));
    grid[i] = gi;
    double acc = 0.0;
    for (double a : x) {
      const double z = (gi - a) * inv_bw;
      const double z2 = 0.5 * z * z;
      if (z2 < 50.0) acc += std::exp(-z2);
    }
    density[i] = acc * norm_c;
  }
  const int valley=std::min_element(density.begin()+13,density.begin()+17)-density.begin();
  const int peak=std::max_element(density.begin()+valley,density.end())-density.begin();
  const double mid=std::accumulate(density.begin()+valley,density.end(),0.0)/(n-valley);
  const double spread=sd(std::vector<double>(density.begin(),density.end()))/std::sqrt(n);
  const double score=(density[peak]-mid)/std::max(spread,1.0);
  return {0.5*std::erfc(score/std::sqrt(2.0)),(grid[peak]+grid[std::min(peak+1,n-1)])/2};
}
}

static NumericVector dynamics_seed(const NumericVector& ms,const NumericVector& mu, Amounts& limits) {
  if (mu.size()!=ms.size()) thisutils::log_message("Spliced and unspliced observations must align", "error");
  std::vector<double> u,s;
  for (int i=0;i<ms.size();++i) if (ms[i]>0 && mu[i]>0) { u.push_back(mu[i]); s.push_back(ms[i]); }
  if (u.size()<=2) return NumericVector(9,NA_REAL);
  limits = {linear_percentile(u,.99), linear_percentile(s,.99)};
  int n=0;
  for (int i=0;i<static_cast<int>(u.size());++i) {
    if (u[i]<=limits.u && s[i]<=limits.s) { u[n]=u[i]; s[n++]=s[i]; }
  }
  u.resize(n);s.resize(n);
  double su=sd(u), ss=sd(s);
  if (su==0 || ss==0) { su=1;ss=1; }
  const double scaling=su/ss;
  for (double& a:u) a/=scaling;
  const double u_extreme=linear_percentile(u,.98), s_extreme=linear_percentile(s,.98);
  double sum_uu=0,sum_s=0,ss2=0,su2=0;
  int nu=0,ns=0;
  for (int i=0;i<n;++i) {
    if (s[i]>=s_extreme) {
      ss2+=sq(s[i]);su2+=s[i]*u[i];sum_s+=s[i];++ns;
    }
    if (s[i]>=s_extreme || u[i]>=u_extreme) { sum_uu+=u[i];++nu; }
  }
  double gamma=su2/ss2+1e-6;
  if(gamma<0.05/scaling) gamma*=1.2;
  else if(gamma>1.5/scaling) gamma/=1.2;
  const ModePeak bimodal_u=high_mode(u),bimodal_s=high_mode(s);
  const double p=std::max(bimodal_u.p,bimodal_s.p);
  Amounts sw_point{sum_uu/nu,sum_s/ns};
  double alpha=sw_point.u,beta=1.0;
  if (p<1e-3) {
    sw_point.u=(sw_point.u+bimodal_u.high)/2;
    alpha=gamma*sw_point.s;
    beta=alpha/sw_point.u;
  }
  const double time=clipped_time(sw_point,{0,0},alpha,beta,gamma);
  return NumericVector::create(alpha,beta,gamma,scaling,time,su,ss,p,bimodal_u.high);
}

// (dynamics_mse replaced by zero-allocation dynamics_mse_core above)

namespace {
using Point = std::vector<double>;
struct Vertex { Point x; double value; };
struct Solution { Vertex best; int iterations; int evaluations; };

template<class Objective>
Solution minimize_simplex(Point start, Objective evaluate, int max_iterations,
                          double x_tol, double f_tol) {
  const int d = start.size();
  int calls = 0;
  auto at = [&](Point p) {
    const double value = evaluate(p);
    ++calls;
    return Vertex{std::move(p), value};
  };
  std::vector<Vertex> vertices;
  vertices.reserve(d + 1);
  vertices.push_back(at(start));
  for (int i = 0; i < d; ++i) {
    Point next = start;
    next[i] = start[i] == 0.0 ? 0.00025 : start[i] * 1.05;
    vertices.push_back(at(std::move(next)));
  }
  auto sort = [&]() {
    std::stable_sort(vertices.begin(), vertices.end(), [](const Vertex& a, const Vertex& b) {
      return a.value < b.value || (std::isnan(b.value) && !std::isnan(a.value));
    });
  };
  sort();
  int iteration = 1;
  for (; iteration < max_iterations; ++iteration) {
    const auto& best = vertices.front();
    const auto& worst = vertices.back();
    double x_diff = 0, f_diff = 0;
    for (int i = 1; i <= d; ++i) {
      f_diff = std::max(f_diff, std::abs(vertices[i].value - best.value));
      for (int j = 0; j < d; ++j)
        x_diff = std::max(x_diff, std::abs(vertices[i].x[j] - best.x[j]));
    }
    if (x_diff <= x_tol && f_diff <= f_tol) break;
    Point center(d, 0.0);
    for (int i = 0; i < d; ++i)
      for (int j = 0; j < d; ++j) center[j] += vertices[i].x[j];
    for (double& x : center) x /= d;
    auto transform = [&](double center_weight, double worst_weight) {
      Point p(d);
      for (int j = 0; j < d; ++j)
        p[j] = center_weight * center[j] + worst_weight * worst.x[j];
      return at(std::move(p));
    };
    Vertex reflected = transform(2.0, -1.0);
    if (reflected.value < best.value) {
      Vertex expanded = transform(3.0, -2.0);
      vertices.back() = expanded.value < reflected.value ? std::move(expanded) : std::move(reflected);
    } else if (reflected.value < vertices[d - 1].value) {
      vertices.back() = std::move(reflected);
    } else {
      const bool outside = reflected.value < worst.value;
      Vertex contracted = outside ? transform(1.5, -0.5) : transform(0.5, 0.5);
      if (outside ? contracted.value <= reflected.value : contracted.value < worst.value) {
        vertices.back() = std::move(contracted);
      } else {
        for (int i = 1; i <= d; ++i) {
          Point p(d);
          for (int j = 0; j < d; ++j)
            p[j] = best.x[j] + 0.5 * (vertices[i].x[j] - best.x[j]);
          vertices[i] = at(std::move(p));
        }
      }
    }
    sort();
  }
  return {std::move(vertices.front()), iteration, calls};
}
}


namespace {
struct FitQuality { double likelihood, variance; int weight_count; };

FitQuality fit_quality(const NumericVector& ms,const NumericVector& mu,
    const NumericVector& p,const NumericVector& fitted,const NumericVector& recomputed,double ratio,
    Amounts limits) {
  double top_u=0,top_s=0;
  std::vector<int> eligible,upper;
  for(int i=0;i<ms.size();++i)
    if(ms[i]>0 && mu[i]>0 && ms[i]<=limits.s && mu[i]<=limits.u) {
      eligible.push_back(i);
      top_u=std::max(top_u,mu[i]); top_s=std::max(top_s,ms[i]);
    }
  for(int i:eligible)
    if(mu[i]>top_u/3 && ms[i]>top_s/3) upper.push_back(i);
  const double a=p[0],b=p[1],g=p[2],scale=p[3],sw=p[4],su=p[5],ss=p[6];
  const Amounts zero{0,0},switch_point=solve(sw,a,b,g,zero);
  auto summarize=[&](const NumericVector& t,bool regularize) {
    double sum=0,signed_sum=0;
    for(int i:upper) {
      const auto y=t[i]<sw ? solve(t[i],a,b,g,zero) : solve(t[i]-sw,0,b,g,switch_point);
      const double dy=(y.s-ms[i])/ss;
      double d=sq((y.u-mu[i]/scale)/su*scale)+sq(dy);
      if(regularize) d+=sq((g/b-ratio)*ms[i]/ss);
      sum+=d; signed_sum+=sign(dy)*std::sqrt(d);
    }
    return Amounts{sum,sum/upper.size()-sq(signed_sum/upper.size())};
  };
  auto l=summarize(fitted,true),var=summarize(recomputed,false);
  const double n=std::max(2.0,upper.size()-.01*ms.size());
  const double variance=l.s==0 ? 1 : l.s;
  const double likelihood=std::exp(-l.u/(2*n*variance)-.5*std::log(2*std::acos(-1.0)*variance));
  return {likelihood,var.s,static_cast<int>(eligible.size())};
}
}

static Rcpp::List dynamics_fit(const NumericVector& ms, const NumericVector& mu,
                        const Connections& graph,
                        DynWorkspace& ws,
                        int max_iter = 10) {
  Amounts limits{};
  NumericVector state = dynamics_seed(ms, mu, limits);
  if (!std::isfinite(state[0])) return Rcpp::List::create(Rcpp::_["fitted"] = false);
  const int n = ms.size();
  const double* ms_ptr = REAL(ms);
  const double* mu_ptr = REAL(mu);
  ws.prepare(n);

  DynParam p;
  for (int i = 0; i < 7; ++i) p[i] = state[i];
  double ratio = NA_REAL, steady_u = state[8];
  bool projection = false;

  DynAssignResult current, cand_assign, alt_assign, tmp_assign;
  dynamics_assign_core(ms_ptr, mu_ptr, n, p, graph, projection, ws, current);
  bool current_projection = projection;

  auto eval_assign = [&](const DynParam& x, DynAssignResult& dst) -> const DynAssignResult& {
    if (projection == current_projection && x == p) return current;
    dynamics_assign_core(ms_ptr, mu_ptr, n, x, graph, projection, ws, dst);
    return dst;
  };
  auto objective = [&](const DynParam& x, const std::vector<double>* at = nullptr) {
    return dynamics_mse_core(ms_ptr, mu_ptr, n, x, ratio, limits, graph, projection, at, ws, tmp_assign);
  };
  double best = objective(p, &current.t);

  auto update = [&](DynParam proposal, bool adjust = true) {
    if (proposal[4] == 0.0) proposal[4] = p[4];
    const DynAssignResult* assigned = &eval_assign(proposal, cand_assign);
    double loss = objective(proposal, &assigned->t);
    bool accepted = loss < best;
    if (adjust) {
      const auto& old_phase = current.phase;
      if (std::find(old_phase.begin(), old_phase.end(), 1) != old_phase.end()) {
        if (!accepted) {
          proposal = p;
          assigned = &eval_assign(proposal, cand_assign);
          loss = objective(proposal, &assigned->t);
        }
        const auto& t = assigned->t;
        double alt = 0.0, max_time = 0.0;
        int equal_to_switch = 0;
        for (int i = 0; i < n; ++i) {
          if (old_phase[i] == 1 && t[i] > alt) alt = t[i];
          if (t[i] > max_time) max_time = t[i];
          equal_to_switch += (t[i] == proposal[4]);
        }
        if (0.0 < alt && alt < proposal[4]) {
          alt += max_time / n * equal_to_switch;
          DynParam alt_proposal = proposal;
          alt_proposal[4] = alt;
          dynamics_assign_core(ms_ptr, mu_ptr, n, alt_proposal, graph, projection, ws, alt_assign);
          const double alt_loss = objective(alt_proposal, &alt_assign.t);
          const Amounts zero{0, 0};
          const double before = solve(proposal[4], proposal[0], proposal[1], proposal[2], zero).u;
          const double after = solve(alt, proposal[0], proposal[1], proposal[2], zero).u;
          if (alt_loss * 0.99 <= std::min(loss, best) || before * 0.99 < after) {
            proposal = alt_proposal;
            assigned = &alt_assign;
            loss = alt_loss;
            accepted = true;
          }
        }
      }
    }
    if (accepted) {
      steady_u *= p[3] / proposal[3];
      p = proposal;
      if (assigned != &current) {
        current = *assigned;
      }
      current_projection = projection;
      best = loss;
    }
  };

  for (double range : {0.5, 0.1}) {
    const double base = p[3];
    for (int i = 0; i < 4; ++i) {
      DynParam z = p;
      z[3] = base + (-1.0 + i * (2.0 / 3.0)) * base * range;
      z[1] *= z[3] / p[3];
      update(z);
    }
  }
  ratio = p[2] / p[1];
  auto stage = [&](std::vector<int> keys, double tolerance, bool refit = true) {
    Point start;
    start.reserve(keys.size());
    for (int i : keys) start.push_back(p[i]);
    auto proposal = [&](const Point& x) {
      DynParam z = p;
      for (int i = 0; i < static_cast<int>(keys.size()); ++i) z[keys[i]] = x[i];
      if (z[4] == 0.0) z[4] = p[4];
      return z;
    };
    std::vector<double> previous_time;
    if (!refit) previous_time = current.t;
    auto result = minimize_simplex(start, [&](const Point& x) {
      const DynParam z = proposal(x);
      return refit ? objective(z) : objective(z, &previous_time);
    }, max_iter / 5, tolerance, tolerance);
    update(proposal(result.best.x));
  };
  if (max_iter > 0) {
    const double base = p[0];
    for (int k = 0; k < 5; ++k) {
      DynParam z = p;
      z[0] = base + (-1.0 + 0.5 * k) * base / 10.0;
      update(z);
    }
    stage({4, 0}, 1e-4);
    stage({4, 1, 3}, 1e-4);
    stage({0, 2}, 1e-2);
    stage({4}, 1e-4);
    stage({4, 0, 1, 2}, 1e-2);
    projection = true;
    update(p, false);
    stage({4, 0, 1, 2}, 1e-2, false);
  }
  update(p);
  const DynAssignResult& final_res = eval_assign(p, cand_assign);
  NumericVector p_vec(p.v.begin(), p.v.end());
  NumericVector t_cur(current.t.begin(), current.t.end());
  NumericVector t_fin(final_res.t.begin(), final_res.t.end());
  NumericVector tau_on(final_res.on.begin(), final_res.on.end());
  NumericVector tau_off(final_res.off.begin(), final_res.off.end());
  auto classification = fit_quality(ms, mu, p_vec, t_cur, t_fin, ratio, limits);
  return Rcpp::List::create(
    Rcpp::_["fitted"] = true,
    Rcpp::_["parameters"] = p_vec,
    Rcpp::_["t"] = t_cur,
    Rcpp::_["tau"] = tau_on,
    Rcpp::_["tau_off"] = tau_off,
    Rcpp::_["steady_u"] = steady_u,
    Rcpp::_["loss"] = best * classification.weight_count,
    Rcpp::_["likelihood"] = classification.likelihood,
    Rcpp::_["variance"] = classification.variance
  );
}

static Rcpp::List dynamics_align(Rcpp::List fit,const Connections& w) {
  NumericVector p=Rcpp::clone(Rcpp::as<NumericVector>(fit["parameters"]));
  NumericVector t=Rcpp::clone(Rcpp::as<NumericVector>(fit["t"]));
  NumericVector tau=Rcpp::clone(Rcpp::as<NumericVector>(fit["tau"]));
  NumericVector tau_off=Rcpp::clone(Rcpp::as<NumericVector>(fit["tau_off"]));
  if(w.active) {
    std::vector<double> src(t.begin(),t.end()), dst(t.size());
    w.apply(src,dst);std::copy(dst.begin(),dst.end(),t.begin());
  }
  double up=0,down=0;int steady=0;
  for(double x:t) {
    if(x<p[4]) up=std::max(up,x);
    if(x>p[4]) down=std::max(down,x-p[4]);
    steady+=(x==p[4] || x==0);
  }
  const double fraction=1-static_cast<double>(steady)/t.size();
  const double span=(up+down)/(fraction==0 ? 1 : fraction);
  const double factor=20/(span==0 ? 1 : span);
  for(int i=0;i<3;++i) p[i]/=factor;
  p[4]*=factor;
  for(int i=0;i<t.size();++i) { t[i]*=factor; tau[i]*=factor; tau_off[i]*=factor; }
  return Rcpp::List::create(Rcpp::_["parameters"]=p,Rcpp::_["t"]=t,Rcpp::_["tau"]=tau,
    Rcpp::_["tau_off"]=tau_off,Rcpp::_["alignment_scaling"]=factor==1 ? NA_REAL : factor,
    Rcpp::_["likelihood"]=fit["likelihood"],Rcpp::_["variance"]=fit["variance"]);
}

// [[Rcpp::export]]
Rcpp::List dynamics_gene_mask_cpp(const NumericMatrix& ms,const NumericMatrix& mu,
    bool use_quantiles, Rcpp::Nullable<Rcpp::LogicalVector> highly_variable=R_NilValue) {
  const int n=ms.ncol(),genes=ms.nrow();
  Rcpp::LogicalVector keep(genes), hvg;
  if (highly_variable.isNotNull()) {
    hvg=Rcpp::LogicalVector(highly_variable.get());
    if(hvg.size()!=genes) thisutils::log_message("Variable gene mask must match expression", "error");
  }
  const double* ms_ptr = REAL(ms);
  const double* mu_ptr = REAL(mu);
  std::vector<double> sy(genes, 0.0), xx(genes, 0.0), xy(genes, 0.0);
  std::vector<double> peak_s(genes, 0.0), peak_u(genes, 0.0);
  for(int i=0;i<n;++i) {
    const double* ms_col = ms_ptr + static_cast<std::size_t>(i) * genes;
    const double* mu_col = mu_ptr + static_cast<std::size_t>(i) * genes;
    for(int g=0;g<genes;++g) {
      const double x=ms_col[g],y=mu_col[g];
      xx[g]+=x*x; xy[g]+=x*y; sy[g]+=y;
      if(x>peak_s[g]) peak_s[g]=x;
      if(y>peak_u[g]) peak_u[g]=y;
    }
  }
  std::vector<double> ratio(genes), center(genes);
  for(int g=0;g<genes;++g) {
    ratio[g]=xx[g]>0 ? xy[g]/xx[g] : 0.0;
    center[g]=sy[g]/n;
  }
  std::vector<double> err(genes, 0.0), total(genes, 0.0);
  for(int i=0;i<n;++i) {
    const double* ms_col = ms_ptr + static_cast<std::size_t>(i) * genes;
    const double* mu_col = mu_ptr + static_cast<std::size_t>(i) * genes;
    for(int g=0;g<genes;++g) {
      const double y=mu_col[g];
      err[g]+=sq(y-ratio[g]*ms_col[g]);
      total[g]+=sq(y-center[g]);
    }
  }
  std::vector<double> r2(genes),rank_score(n);
  int selected=0;
  for(int g=0;g<genes;++g) {
    r2[g]=1.0-err[g]/total[g];
    if(std::isnan(r2[g])) r2[g]=0.0;
    const bool eligible = r2[g] > .01 && peak_s[g] > 0 && peak_u[g] > 0 &&
      (hvg.size() == 0 || hvg[g] == TRUE);
    double ratio_g = ratio[g];
    if (use_quantiles && eligible) {
      const double inv_s = 1.0 / std::max(peak_s[g], 1e-3);
      const double inv_u = 1.0 / std::max(peak_u[g], 1e-3);
      for(int i=0;i<n;++i)
        rank_score[i]=ms_ptr[g + static_cast<std::size_t>(i)*genes]*inv_s +
                      mu_ptr[g + static_cast<std::size_t>(i)*genes]*inv_u;
      const double cutoff=linear_percentile(rank_score,.95);
      double qxx=0.0, qxy=0.0;
      for(int i=0;i<n;++i) {
        if(rank_score[i]>=cutoff) {
          const double x=ms_ptr[g + static_cast<std::size_t>(i)*genes];
          const double y=mu_ptr[g + static_cast<std::size_t>(i)*genes];
          qxx+=x*x; qxy+=x*y;
        }
      }
      ratio_g=qxx>0 ? qxy/qxx : 0.0;
    }
    keep[g] = eligible && ratio_g > .01;
    selected+=keep[g];
  }
  if(selected<2) {
    const double limit=linear_percentile(r2,.8);
    for(int g=0;g<genes;++g) keep[g]=r2[g]>limit;
  }
  return Rcpp::List::create(Rcpp::_["selected"]=keep,Rcpp::_["r2"]=r2);
}

// [[Rcpp::export]]
Rcpp::List scanpy_dynamical_fit_cpp(
    const NumericMatrix& Ms,const NumericMatrix& Mu,
    const Rcpp::IntegerVector& genes,
    Rcpp::Nullable<Rcpp::S4> graph=R_NilValue) {
  const int n_genes=Ms.nrow(), n_cells=Ms.ncol();
  if(Mu.nrow()!=n_genes || Mu.ncol()!=n_cells || n_genes<1 || n_cells<3)
    thisutils::log_message("Spliced and unspliced matrices must have matching, nontrivial shapes", "error");
  const Connections connections(graph, n_cells);
  const int n_req = genes.size();
  std::vector<bool> seen(n_genes,false);
  std::vector<int> req_idx(n_req);
  for(int k=0;k<n_req;++k) {
    const int idx=genes[k];
    if(idx<1 || idx>n_genes || seen[idx-1]) thisutils::log_message("Invalid or duplicate gene index", "error");
    seen[idx-1]=true;
    req_idx[k]=idx-1;
  }
  std::vector<int> fitted;
  std::vector<Rcpp::List> fits;
  fitted.reserve(n_req);
  fits.reserve(n_req);
  const double* ms_ptr = REAL(Ms);
  const double* mu_ptr = REAL(Mu);
  constexpr int kTile = 64;
  std::vector<NumericVector> s_tile, u_tile;
  s_tile.reserve(kTile);
  u_tile.reserve(kTile);
  DynWorkspace dyn_ws;
  for(int base=0;base<n_req;base+=kTile) {
    const int block=std::min(kTile, n_req-base);
    s_tile.clear(); u_tile.clear();
    std::vector<double*> s_ptrs(block), u_ptrs(block);
    for(int b=0;b<block;++b) {
      s_tile.emplace_back(n_cells);
      u_tile.emplace_back(n_cells);
      s_ptrs[b]=REAL(s_tile[b]);
      u_ptrs[b]=REAL(u_tile[b]);
    }
    for(int i=0;i<n_cells;++i) {
      const double* ms_col = ms_ptr + static_cast<std::size_t>(i)*n_genes;
      const double* mu_col = mu_ptr + static_cast<std::size_t>(i)*n_genes;
      for(int b=0;b<block;++b) {
        const int g=req_idx[base+b];
        s_ptrs[b][i]=ms_col[g];
        u_ptrs[b][i]=mu_col[g];
      }
    }
    for(int b=0;b<block;++b) {
      auto f=dynamics_fit(s_tile[b],u_tile[b],connections,dyn_ws);
      if(Rcpp::as<bool>(f["fitted"])) {
        fitted.push_back(req_idx[base+b]);
        fits.push_back(dynamics_align(f,connections));
        fits.back()["loss"]=f["loss"];
      }
    }
  }
  if(fits.size()<2) thisutils::log_message("scVelo dynamics requires at least two fitted genes", "error");
  const int count=static_cast<int>(fits.size());
  NumericMatrix spliced(n_cells,count),unspliced(n_cells,count),tau(n_cells,count),off(n_cells,count),p(count,7);
  NumericVector alpha(n_genes,NA_REAL),beta(n_genes,NA_REAL),gamma(n_genes,NA_REAL),switch_time(n_genes,NA_REAL),
    likelihood(n_genes,NA_REAL),var(n_genes,NA_REAL),scaling(n_genes,NA_REAL),loss(n_genes,NA_REAL),
    time_scale(n_genes,NA_REAL);
  Rcpp::LogicalVector present(n_genes);
  double* sp_ptr = REAL(spliced);
  double* un_ptr = REAL(unspliced);
  for(int i=0;i<n_cells;++i) {
    const double* ms_col = ms_ptr + static_cast<std::size_t>(i)*n_genes;
    const double* mu_col = mu_ptr + static_cast<std::size_t>(i)*n_genes;
    for(int j=0;j<count;++j) {
      const int g=fitted[j];
      sp_ptr[i + static_cast<std::size_t>(j)*n_cells]=ms_col[g];
      un_ptr[i + static_cast<std::size_t>(j)*n_cells]=mu_col[g];
    }
  }
  for(int j=0;j<count;++j) {
    const int g=fitted[j];
    NumericVector p_j=fits[j]["parameters"];
    NumericVector t_j=fits[j]["tau"],off_j=fits[j]["tau_off"];
    std::copy(t_j.begin(), t_j.end(), REAL(tau) + static_cast<std::size_t>(j)*n_cells);
    std::copy(off_j.begin(), off_j.end(), REAL(off) + static_cast<std::size_t>(j)*n_cells);
    for(int k=0;k<7;++k) p(j,k)=p_j[k];
    alpha[g]=p_j[0]; beta[g]=p_j[1]/p_j[3]; gamma[g]=p_j[2];
    scaling[g]=p_j[3];switch_time[g]=p_j[4];
    likelihood[g]=Rcpp::as<double>(fits[j]["likelihood"]);
    var[g]=Rcpp::as<double>(fits[j]["variance"]);
    loss[g]=Rcpp::as<double>(fits[j]["loss"]);
    time_scale[g]=Rcpp::as<double>(fits[j]["alignment_scaling"]);
    present[g]=true;
  }
  Rcpp::List velocities=dynamics_posterior(spliced,unspliced,tau,off,p,graph);
  NumericMatrix vt=velocities["spliced"],wt=velocities["unspliced"];
  NumericMatrix v(n_genes,n_cells),uv(n_genes,n_cells);
  std::fill(v.begin(),v.end(),NA_REAL); std::fill(uv.begin(),uv.end(),NA_REAL);
  const double* vt_ptr = REAL(vt);
  const double* wt_ptr = REAL(wt);
  double* v_ptr = REAL(v);
  double* uv_ptr = REAL(uv);
  for(int i=0;i<n_cells;++i) {
    double* v_col = v_ptr + static_cast<std::size_t>(i)*n_genes;
    double* uv_col = uv_ptr + static_cast<std::size_t>(i)*n_genes;
    for(int j=0;j<count;++j) {
      const int g=fitted[j];
      v_col[g]=vt_ptr[i + static_cast<std::size_t>(j)*n_cells];
      uv_col[g]=wt_ptr[i + static_cast<std::size_t>(j)*n_cells];
    }
  }
  return Rcpp::List::create(Rcpp::_["alpha"]=alpha,Rcpp::_["beta"]=beta,Rcpp::_["gamma"]=gamma,
    Rcpp::_["t_"]=switch_time,Rcpp::_["scaling"]=scaling,Rcpp::_["alignment_scaling"]=time_scale,
    Rcpp::_["likelihood"]=likelihood,Rcpp::_["variance"]=var,Rcpp::_["loss"]=loss,
    Rcpp::_["fitted"]=present,Rcpp::_["n_fitted"]=count,Rcpp::_["velocity"]=v,
    Rcpp::_["unspliced_velocity"]=uv);
}
