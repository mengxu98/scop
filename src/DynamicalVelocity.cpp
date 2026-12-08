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
  std::sort(v.begin(), v.end());
  const double index = (v.size() - 1) * q;
  const size_t lo = std::floor(index), hi = std::ceil(index);
  const double gap = v[hi] - v[lo], mix = index - lo;
  return mix < 0.5 ? v[lo] + gap * mix : v[hi] - gap * (1 - mix);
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
  double percentile;
  if (std::all_of(pooled.begin(), pooled.end(), [](double v) { return std::isfinite(v); })) {
    const double index = (pooled.size() - 1) * .995;
    const std::size_t lo = std::floor(index), hi = std::ceil(index);
    std::nth_element(pooled.begin(), pooled.begin() + lo, pooled.end());
    const double low = pooled[lo];
    const double high = lo == hi ? low : *std::min_element(pooled.begin() + hi, pooled.end());
    const double gap = high - low, mix = index - lo;
    percentile = mix < 0.5 ? low + gap * mix : high - gap * (1 - mix);
  } else {
    percentile = linear_percentile(std::move(pooled), .995);
  }
  const double limit = 3.0 * percentile;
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

static Rcpp::List dynamics_assignment(const NumericVector& ms, const NumericVector& mu,
                               const NumericVector& p, const Connections& w,
                               bool projection = false) {
  const int n = ms.size();
  if (n == 0 || mu.size() != n || p.size() != 7)
    thisutils::log_message("Fitted parameters or observations have an invalid shape", "error");
  const double a = p[0], b = p[1], g = p[2], scale = p[3], sw = p[4];
  const double su = p[5] / scale, ss = p[6];
  const Amounts zero{0,0}, sw_point = solve(sw,a,b,g,zero), inf{a/b,a/g};
  std::vector<double> on(n), off(n), smoothed0(n), smoothed1(n);
  std::array<std::vector<double>,4> d;
  for (auto& v : d) v.resize(n);
  double last_off = 0;
  auto observation = [&](int i) { return Amounts{mu[i] / scale, ms[i]}; };
  auto distance = [&](Amounts x, Amounts y) {
    return sq((x.u-y.u)/su) + sq((x.s-y.s)/ss);
  };
  for (int i = 0; i < n; ++i) {
    const auto x = observation(i);
    on[i] = std::min(std::max(clipped_time(x, zero, a,b,g), 0.0), sw);
    off[i] = clipped_time(x, sw_point, 0,b,g);
    if (x.s > 0) last_off = std::max(last_off,off[i]);
  }
  for (double& t : off) t = std::min(std::max(t,0.0),last_off);
  if (projection && b < g) {
    double first = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i)
      if (ms[i] > 0) first = std::min(first, mu[i] / scale);
    const double last = clipped_time({first,0},sw_point,0,b,b);
    const int knots = std::clamp(n/5,200,500);
    std::vector<Amounts> growing(knots), falling(knots-1);
    std::vector<double> times(knots), times_off(knots-1);
    for (int k=0;k<knots;++k) {
      const double t=k==knots-1 ? sw : k*(sw/(knots-1));
      times[k]=t; growing[k]=solve(t,a,b,g,zero);
      if (k>0) {
        const double u=k==knots-1 ? last : k*(last/(knots-1));
        times_off[k-1]=u; falling[k-1]=solve(u,0,b,g,sw_point);
      }
    }
    auto curve_index = [](const std::vector<Amounts>& curve) {
      std::vector<int> index(curve.size());
      std::iota(index.begin(), index.end(), 0);
      if (!std::all_of(curve.begin(), curve.end(), [](Amounts p) {
        return std::isfinite(p.u) && std::isfinite(p.s);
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
    auto nearest = [&](Amounts x,const std::vector<Amounts>& curve,const std::vector<double>& time,
                       const std::vector<int>& index) {
      int argmin=0;
      double best=sq(curve[0].u-x.u)+sq(curve[0].s-x.s);
      if (index.empty() || !std::isfinite(x.u) || !std::isfinite(x.s) || !std::isfinite(best)) {
        for (int k=1;k<static_cast<int>(curve.size());++k) {
          const double loss=sq(curve[k].u-x.u)+sq(curve[k].s-x.s);
          if(loss<best) {best=loss;argmin=k;}
        }
      } else {
        auto split=std::lower_bound(index.begin(),index.end(),x.u,
          [&](int k,double u){return curve[k].u<u;});
        auto consider=[&](int k) {
          const double loss=sq(curve[k].u-x.u)+sq(curve[k].s-x.s);
          if(loss<best || (loss==best && k<argmin)) {best=loss;argmin=k;}
        };
        for (auto q=split;q!=index.end();++q) {
          if (sq(curve[*q].u-x.u)>best) break;
          consider(*q);
        }
        for (auto q=split;q!=index.begin();) {
          --q;
          if (sq(curve[*q].u-x.u)>best) break;
          consider(*q);
        }
      }
      return time[argmin];
    };
    for(int i=0;i<n;++i) {
      const auto x=observation(i);
      on[i]=nearest(x,growing,times,grow_index);
      off[i]=nearest(x,falling,times_off,fall_index);
    }
  }
  auto fill_distances = [&]() {
    for (int i = 0; i < n; ++i) {
      const auto x = observation(i);
      d[0][i] = distance(x,solve(off[i],0,b,g,sw_point));
      d[1][i] = distance(x,solve(on[i],a,b,g,zero));
    }
  };
  auto smooth = [&](int from) {
    if (!w.active) return;
    w.apply_pair(d[from], d[from + 1], smoothed0, smoothed1);
    std::swap(d[from], smoothed0);
    std::swap(d[from + 1], smoothed1);
  };
  fill_distances(); smooth(0);
  std::vector<int> on_ids, off_ids;
  for (int i = 0; i < n; ++i)
    (d[1][i] < d[0][i] ? on_ids : off_ids).push_back(i);
  if (constrain_gaps(on,off,on_ids,off_ids)) {
    fill_distances();
    smooth(0);
  }
  for (int i = 0; i < n; ++i) {
    const auto x = observation(i);
    d[2][i] = distance(x,zero);
    d[3][i] = distance(x,inf);
  }
  smooth(2);
  NumericVector t(n), tau(n);
  Rcpp::IntegerVector phase(n);
  for (int i = 0; i < n; ++i) {
    int best = 0;
    for (int j = 1; j < 4; ++j) if (d[j][i]<d[best][i]) best = j;
    phase[i] = (best == 1 || best == 2);
    tau[i] = best == 1 ? on[i] : 0;
    t[i] = phase[i] ? tau[i] : sw + (best == 0 ? off[i] : 0);
  }
  return Rcpp::List::create(Rcpp::_["t"] = t,Rcpp::_["tau"] = tau,Rcpp::_["phase"] = phase,
    Rcpp::_["candidate_on"] = on,Rcpp::_["candidate_off"] = off);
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
  for (int i=0;i<n;++i) {
    grid[i] = i==n-1 ? to : from + i*((to-from)/(n-1));
    for (double a:x) density[i] += std::exp(-.5*sq((grid[i]-a)/bandwidth));
    density[i] /= x.size()*bandwidth*std::sqrt(2*std::acos(-1.0));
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

static double dynamics_mse(const NumericVector& ms, const NumericVector& mu,
                    const NumericVector& p, double initial_ratio, Amounts limits,
                    const Connections& connection,
                    bool projection = false, Rcpp::Nullable<NumericVector> fixed_time = R_NilValue) {
  NumericVector time;
  if (fixed_time.isNotNull()) time=NumericVector(fixed_time.get());
  else {
    auto assigned=dynamics_assignment(ms,mu,p,connection,projection);
    time=assigned["t"];
  }
  const double a=p[0],b=p[1],g=p[2],scale=p[3],sw=p[4];
  const double su=p[5],ss=p[6];
  const Amounts zero{0,0},sw_point=solve(sw,a,b,g,zero);
  double total=0;
  int count=0;
  for(int i=0;i<ms.size();++i) {
    if(ms[i]<=0 || mu[i]<=0 || ms[i]>limits.s || mu[i]>limits.u) continue;
    const Amounts pred=time[i]<sw ? solve(time[i],a,b,g,zero)
                                 : solve(time[i]-sw,0,b,g,sw_point);
    total += sq((pred.u-mu[i]/scale)/su*scale) + sq((pred.s-ms[i])/ss)
           + (std::isfinite(initial_ratio) ? sq((g/b-initial_ratio)*ms[i]/ss) : 0.0);
    ++count;
  }
  return total/count;
}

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

static Rcpp::List dynamics_fit(const NumericVector& ms,const NumericVector& mu,
                        const Connections& graph,
                        int max_iter=10) {
  Amounts limits{};
  NumericVector state=dynamics_seed(ms,mu,limits);
  if (!std::isfinite(state[0])) return Rcpp::List::create(Rcpp::_["fitted"]=false);
  NumericVector p(state.begin(),state.begin()+7);
  double ratio=NA_REAL, steady_u=state[8];
  bool projection=false;
  auto assignment=[&](const NumericVector& x) {
    return dynamics_assignment(ms,mu,x,graph,projection);
  };
  auto objective=[&](const NumericVector& x, Rcpp::Nullable<NumericVector> at=R_NilValue) {
    return dynamics_mse(ms,mu,x,ratio,limits,graph,projection,at);
  };
  auto t_of=[](const Rcpp::List& vars)->NumericVector {return vars["t"];};
  auto phase_of=[](const Rcpp::List& vars)->Rcpp::IntegerVector {return vars["phase"];};
  auto current=assignment(p);
  bool current_projection=projection;
  auto cached_assignment=[&](const NumericVector& x) {
    return projection==current_projection &&
      std::memcmp(x.begin(),p.begin(),p.size()*sizeof(double))==0 ? current : assignment(x);
  };
  double best=objective(p,t_of(current));

  auto update=[&](NumericVector proposal,bool adjust=true) {
    if (proposal[4]==0) proposal[4]=p[4];
    auto assigned=cached_assignment(proposal);
    auto t=t_of(assigned);
    double loss=objective(proposal,t);
    bool accepted=loss<best;
    if (adjust) {
      auto old_phase=phase_of(current);
      if (std::find(old_phase.begin(),old_phase.end(),1)!=old_phase.end()) {
        if (!accepted) {
          proposal=Rcpp::clone(p);
          assigned=cached_assignment(proposal);
          t=t_of(assigned);
          loss=objective(proposal,t);
        }
        double alt=0, max_time=0;
        int equal_to_switch=0;
        for (int i=0;i<t.size();++i) {
          if (old_phase[i]==1) alt=std::max(alt,t[i]);
          max_time=std::max(max_time,t[i]);
          equal_to_switch+=(t[i]==proposal[4]);
        }
        if (0<alt && alt<proposal[4]) {
          alt+=max_time/t.size()*equal_to_switch;
          NumericVector alt_proposal=Rcpp::clone(proposal);
          alt_proposal[4]=alt;
          auto alt_assigned=assignment(alt_proposal);
          double alt_loss=objective(alt_proposal,t_of(alt_assigned));
          Amounts zero{0,0};
          double before=solve(proposal[4],proposal[0],proposal[1],proposal[2],zero).u;
          double after=solve(alt,proposal[0],proposal[1],proposal[2],zero).u;
          if (alt_loss*.99<=std::min(loss,best) || before*.99<after) {
            proposal=alt_proposal;
            assigned=alt_assigned;
            loss=alt_loss;
            accepted=true;
          }
        }
      }
    }
    if (accepted) {
      steady_u*=p[3]/proposal[3];
      p=proposal;
      current=assigned;
      current_projection=projection;
      best=loss;
    }
  };

  for(double range:{.5,.1}) {
    const double base=p[3];
    for(int i=0;i<4;++i) {
      NumericVector z=Rcpp::clone(p);
      z[3]=base+(-1+i*(2.0/3))*base*range;
      z[1]*=z[3]/p[3];
      update(z);
    }
  }
  ratio=p[2]/p[1];
  auto stage=[&](std::vector<int> keys,double tolerance,bool refit=true) {
    Point start;
    for(int i:keys) start.push_back(p[i]);
    auto proposal=[&](const Point& x) {
      NumericVector z=Rcpp::clone(p);
      for(int i=0;i<static_cast<int>(keys.size());++i) z[keys[i]]=x[i];
      if(z[4]==0) z[4]=p[4];
      return z;
    };
    const auto previous_time=t_of(current);
    auto result=minimize_simplex(start,[&](const Point& x) {
       const auto z=proposal(x);
       return refit ? objective(z) : objective(z,previous_time);
    },max_iter/5,tolerance,tolerance);
    update(proposal(result.best.x));
  };
  if(max_iter>0) {
    const double base=p[0];
    for(int k=0;k<5;++k) {
      auto z=Rcpp::clone(p); z[0]=base+(-1+.5*k)*base/10; update(z);
    }
    stage({4,0},1e-4);
    stage({4,1,3},1e-4);
    stage({0,2},1e-2);
    stage({4},1e-4);
    stage({4,0,1,2},1e-2);
    projection=true;
    update(Rcpp::clone(p),false);
    stage({4,0,1,2},1e-2,false);
  }
  update(Rcpp::clone(p));
  auto final=cached_assignment(p);
  auto classification=fit_quality(ms,mu,p,t_of(current),t_of(final),ratio,limits);
  return Rcpp::List::create(Rcpp::_["fitted"]=true,Rcpp::_["parameters"]=p,
    Rcpp::_["t"]=current["t"],Rcpp::_["tau"]=final["candidate_on"],
    Rcpp::_["tau_off"]=final["candidate_off"],Rcpp::_["steady_u"]=steady_u,
    Rcpp::_["loss"]=best*classification.weight_count,
    Rcpp::_["likelihood"]=classification.likelihood,Rcpp::_["variance"]=classification.variance);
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
  int n=ms.ncol(),genes=ms.nrow();
  Rcpp::LogicalVector keep(genes), hvg;
  if (highly_variable.isNotNull()) {
    hvg=Rcpp::LogicalVector(highly_variable.get());
    if(hvg.size()!=genes) thisutils::log_message("Variable gene mask must match expression", "error");
  }
  std::vector<double> r2(genes),rank_score(n);
  int selected=0;
  for(int g=0;g<genes;++g) {
    double sy=0,xx=0,xy=0,peak_s=0,peak_u=0;
    for(int i=0;i<n;++i) {
      const double x=ms(g,i),y=mu(g,i);
      xx+=x*x;xy+=x*y;sy+=y;
      peak_s=std::max(peak_s,x); peak_u=std::max(peak_u,y);
    }
    double ratio=xx>0 ? xy/xx : 0;
    const double center=sy/n;
    double err=0,total=0;
    for(int i=0;i<n;++i) {
      err+=sq(mu(g,i)-ratio*ms(g,i));
      total+=sq(mu(g,i)-center);
    }
    r2[g]=1-err/total;
    if(std::isnan(r2[g])) r2[g]=0;
    if(use_quantiles) {
      for(int i=0;i<n;++i)
        rank_score[i]=ms(g,i)/std::max(peak_s,1e-3)+mu(g,i)/std::max(peak_u,1e-3);
      const double cutoff=linear_percentile(rank_score,.95);
      xx=xy=0;
      for(int i=0;i<n;++i)
        if(rank_score[i]>=cutoff) {xx+=sq(ms(g,i));xy+=ms(g,i)*mu(g,i);}
      ratio=xx>0 ? xy/xx : 0;
    }
    keep[g]=r2[g]>.01 && ratio>.01 && peak_s>0 && peak_u>0 && (hvg.size()==0 || hvg[g]==TRUE);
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
  std::vector<bool> seen(n_genes,false);
  std::vector<int> fitted;
  std::vector<Rcpp::List> fits;
  for(int idx:genes) {
    if(idx<1 || idx>n_genes || seen[idx-1]) thisutils::log_message("Invalid or duplicate gene index", "error");
    seen[idx-1]=true;
    NumericVector s=Ms(idx-1,Rcpp::_),u=Mu(idx-1,Rcpp::_);
    auto f=dynamics_fit(s,u,connections);
    if(Rcpp::as<bool>(f["fitted"])) {
      fitted.push_back(idx-1);
      fits.push_back(dynamics_align(f,connections));
      fits.back()["loss"]=f["loss"];
    }
  }
  if(fits.size()<2) thisutils::log_message("scVelo dynamics requires at least two fitted genes", "error");
  const int count=static_cast<int>(fits.size());
  NumericMatrix spliced(n_cells,count),unspliced(n_cells,count),tau(n_cells,count),off(n_cells,count),p(count,7);
  NumericVector alpha(n_genes,NA_REAL),beta(n_genes,NA_REAL),gamma(n_genes,NA_REAL),switch_time(n_genes,NA_REAL),
    likelihood(n_genes,NA_REAL),var(n_genes,NA_REAL),scaling(n_genes,NA_REAL),loss(n_genes,NA_REAL),
    time_scale(n_genes,NA_REAL);
  Rcpp::LogicalVector present(n_genes);
  for(int j=0;j<count;++j) {
    const int g=fitted[j];
    NumericVector p_j=fits[j]["parameters"];
    NumericVector t_j=fits[j]["tau"],off_j=fits[j]["tau_off"];
    for(int i=0;i<n_cells;++i) {
      spliced(i,j)=Ms(g,i); unspliced(i,j)=Mu(g,i);
      tau(i,j)=t_j[i]; off(i,j)=off_j[i];
    }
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
  for(int g=0;g<count;++g)
    for(int i=0;i<n_cells;++i) {
      v(fitted[g],i)=vt(i,g); uv(fitted[g],i)=wt(i,g);
    }
  return Rcpp::List::create(Rcpp::_["alpha"]=alpha,Rcpp::_["beta"]=beta,Rcpp::_["gamma"]=gamma,
    Rcpp::_["t_"]=switch_time,Rcpp::_["scaling"]=scaling,Rcpp::_["alignment_scaling"]=time_scale,
    Rcpp::_["likelihood"]=likelihood,Rcpp::_["variance"]=var,Rcpp::_["loss"]=loss,
    Rcpp::_["fitted"]=present,Rcpp::_["n_fitted"]=count,Rcpp::_["velocity"]=v,
    Rcpp::_["unspliced_velocity"]=uv);
}
