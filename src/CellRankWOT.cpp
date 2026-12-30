#include <RcppArmadillo.h>
#include <algorithm>
#include <limits>
#include <random>

// [[Rcpp::depends(RcppArmadillo)]]
using arma::mat;
using arma::vec;

namespace {
struct Transport {
  const mat& cost;
  const vec& p;
  const double l1, l2;
  const vec q;
  const double n, m;
  double e, a1, a2;
  vec u, v, a, b, penal_u, penal_v, target_projection;
  mat k;
  Transport(const mat& c, const vec& g, double l1_, double l2_):
    cost(c), p(g), l1(l1_), l2(l2_), q(c.n_cols, arma::fill::value(arma::mean(g))),
    n(c.n_rows), m(c.n_cols), u(c.n_rows, arma::fill::zeros),
    v(c.n_cols, arma::fill::zeros), a(c.n_rows, arma::fill::ones),
    b(c.n_cols, arma::fill::ones) {}
  void absorb() { u += e * arma::log(a); v += e * arma::log(b); }
  void reset(double eps) {
    e = eps; a1 = l1 / (l1 + e); a2 = l2 / (l2 + e);
    penal_u = arma::exp(-u / (l1 + e));
    penal_v = arma::exp(-v / (l2 + e));
    k = -cost;
    k.each_col() += u;
    k.each_row() += v.t();
    k.transform([this](double value) { return std::exp(value / e); });
    a.ones(); b.ones();
  }
  void step(double tau) {
    a = arma::pow(p / (k * (b / m)), a1) % penal_u;
    target_projection = k.t() * (a / n);
    b = arma::pow(q / target_projection, a2) % penal_v;
    if (std::max(a.max(), b.max()) > tau) {
      absorb(); reset(e);
      target_projection.reset();
    }
  }
  mat plan(bool normalized = true) const {
    mat output = k;
    output.each_col() %= a;
    output.each_row() %= b.t();
    if (normalized) output /= m;
    return output;
  }
  double gap(double prior, bool& recovered) const {
    const vec x = a % (k * (b / m));
    const vec y = target_projection.is_empty() ? vec(b % (k.t() * (a / n))) : vec(b % target_projection);
    const vec log_a = arma::log(a % arma::exp(u / e));
    const vec log_b = arma::log(b % arma::exp(v / e));
    const double mass = arma::mean(x);
    double entropy = arma::dot(x, log_a) / n + arma::dot(y, log_b) / m;
    if (!std::isfinite(entropy)) {
      recovered = true;
      double score = 0.;
      for (arma::uword j = 0; j < cost.n_cols; ++j)
        for (arma::uword i = 0; i < cost.n_rows; ++i) {
          const double r = (k(i,j) * a[i]) * b[j];
          if (r != 0.) score += r * (std::log(r) + cost(i,j) / e);
        }
      entropy = score / (n * m);
    }
    const double primal =
      l1 * arma::mean(x % arma::log(x / p) - x + p) +
      l2 * arma::mean(y % arma::log(y / q) - y + q) +
      e * (entropy - mass + prior);
    const double dual =
      -l1 * arma::mean(p % (arma::exp(-e * log_a / l1) - 1)) -
       l2 * arma::mean(q % (arma::exp(-e * log_b / l2) - 1)) -
       e * (mass - prior);
    return (primal - dual) / std::abs(primal);
  }
};

mat wot_log_plan(const mat& cost, const vec& p, double l1, double l2, double e,
                 double tolerance, int max_iter) {
  const double n = cost.n_rows, m = cost.n_cols;
  const double a1 = l1 / (l1 + e), a2 = l2 / (l2 + e);
  const vec log_p = arma::log(p);
  const double log_q = std::log(arma::mean(p));
  vec u(cost.n_rows), v(cost.n_cols, arma::fill::zeros);
  vec row_max(cost.n_rows), row_sum(cost.n_rows);
  for (int iteration = 0; iteration < max_iter; ++iteration) {
    if (iteration % 32 == 0) Rcpp::checkUserInterrupt();
    row_max.fill(-arma::datum::inf);
    for (arma::uword j = 0; j < cost.n_cols; ++j)
      for (arma::uword i = 0; i < cost.n_rows; ++i)
        row_max[i] = std::max(row_max[i], v[j] - cost(i,j));
    row_sum.zeros();
    for (arma::uword j = 0; j < cost.n_cols; ++j)
      for (arma::uword i = 0; i < cost.n_rows; ++i)
        row_sum[i] += std::exp((v[j] - cost(i,j) - row_max[i]) / e);
    u = a1 * (e * (log_p - arma::log(row_sum / m)) - row_max);
    double error = 0;
    for (arma::uword j = 0; j < cost.n_cols; ++j) {
      double peak = -arma::datum::inf;
      for (arma::uword i = 0; i < cost.n_rows; ++i)
        peak = std::max(peak, u[i] - cost(i,j));
      double sum = 0;
      for (arma::uword i = 0; i < cost.n_rows; ++i)
        sum += std::exp((u[i] - cost(i,j) - peak) / e);
      const double value = a2 * (e * (log_q - std::log(sum / n)) - peak);
      error = std::max(error, std::abs(value - v[j]));
      v[j] = value;
    }
    if (!u.is_finite() || !v.is_finite()) break;
    if (error > e * tolerance * (1 - a1 * a2)) continue;
    mat plan(cost.n_rows, cost.n_cols);
    for (arma::uword j = 0; j < cost.n_cols; ++j)
      for (arma::uword i = 0; i < cost.n_rows; ++i)
        plan(i,j) = std::exp(((u[i] - cost(i,j)) + v[j]) / e) / m;
    if (!plan.is_finite() || arma::sum(plan, 1).min() <= 0 || arma::sum(plan, 0).min() <= 0)
      Rcpp::stop("Overflow in Waddington-OT: transport mass is outside the representable range. Check the input layer and normalization.");
    return plan;
  }
  Rcpp::stop("Overflow in Waddington-OT: log-domain iterations did not converge.");
}

mat solve(const mat& cost, const vec& p, double l1, double l2, double epsilon,
          double eps0, double tau, int per_stage, double tol, int max_iter,
          bool fixed, int scaling_iter, int inner_iter, int extra, double& prior, bool& recovered) {
  Transport state(cost, p, l1, l2);
  if (fixed) {
    const bool warm = !std::isnan(tau);
    const double limit = warm ? tau : R_PosInf;
    state.reset(warm ? eps0 : epsilon);
    int anneal = 0;
    for (int i = 1; i <= scaling_iter; ++i) {
      state.step(limit);
      if (warm && i % inner_iter == 0) {
        state.absorb(); ++anneal;
        state.reset(epsilon + (eps0 - epsilon) * std::exp(-anneal));
      }
      if (i % 256 == 0) Rcpp::checkUserInterrupt();
    }
    for (int i = 0; i < extra; ++i) {
      state.step(R_PosInf);
      if (i % 256 == 0) Rcpp::checkUserInterrupt();
    }
    return state.plan();
  }
  double factor = std::exp(-std::log(epsilon) / 5.);
  double eps = eps0;
  int iter = 0;
  for (int stage = 0; stage <= 5; ++stage) {
    state.reset(eps);
    const bool last = stage == 5;
    if (last && std::isnan(prior)) {
      prior = 0.;
      for (double c : cost) prior += std::exp(-c / eps);
      prior /= state.n * state.m;
    }
    double error = R_PosInf;
    do {
      vec before_a, before_b;
      const int steps = last ? per_stage : 5;
      for (int j = 0; j < steps; ++j) {
        if (!last && j == steps - 1) {before_a = state.a; before_b = state.b;}
        state.step(tau);
        if (++iter >= max_iter) {
          Rcpp::warning("Reached maximum iterations before Waddington-OT converged");
          return state.plan(false);
        }
      }
      if (last) {
        error = state.gap(prior, recovered);
      } else {
        const vec ua = arma::exp(state.u / eps), vb = arma::exp(state.v / eps);
        const auto norm = [](const vec& v) {
          const double value = arma::norm(v);
          return value > .99 * std::sqrt(std::numeric_limits<double>::max()) ?
            std::sqrt(arma::dot(v,v)) : value;
        };
        error = std::max(norm((state.a - before_a) % ua) / (1 + norm(state.a % ua)),
                         norm((state.b - before_b) % vb) / (1 + norm(state.b % vb)));
      }
      if (!std::isfinite(error)) {
        recovered = true;
        if (last || std::isinf(error) || !state.a.is_finite() || !state.b.is_finite() ||
            !state.u.is_finite() || !state.v.is_finite()) {
          state.k.reset();
          return wot_log_plan(cost, p, l1, l2, epsilon * eps0, tol, max_iter);
        }
      }
      Rcpp::checkUserInterrupt();
    } while (error > (last ? tol : 1e-6));
    if (!last) {state.absorb(); eps /= factor;}
  }
  return state.plan();
}
}

// [[Rcpp::export(rng = false)]]
Rcpp::List cellrank_wot_transport_cpp(const arma::mat& cost, arma::vec growth, int growth_iters = 3,
  double lambda1 = 1.0, double lambda2 = 50., double epsilon = .05, double epsilon0 = 1.,
  double tau = 10000., int batch_size = 5, double tolerance = 1e-8, int max_iter = 10000000,
  bool fixed = false, int scaling_iter = 3000, int inner_iter_max = 50, int extra_iter = 1000) {
  if (!cost.n_rows || !cost.n_cols || cost.n_rows != growth.n_elem ||
      !cost.is_finite() || cost.min() < 0 || !growth.is_finite() || growth.min() <= 0 ||
      !(lambda1 > 0 && lambda2 > 0 && epsilon > 0 && epsilon0 > 0 && tolerance > 0) ||
      !std::isfinite(lambda1) || !std::isfinite(lambda2) || !std::isfinite(tolerance) ||
      !std::isfinite(epsilon) || !std::isfinite(epsilon0) || !std::isfinite(epsilon * epsilon0) ||
      growth_iters < 1 || growth_iters == std::numeric_limits<int>::max() || batch_size < 1 || max_iter < 1 || scaling_iter < 1 ||
      inner_iter_max < 1 || extra_iter < 0 || (!fixed && !(tau > 0))) {
    Rcpp::stop("Invalid Waddington-OT costs, growth or solver settings");
  }
  mat plan, masses(cost.n_rows, growth_iters + 1);
  double prior = R_NaN;
  bool recovered = false;
  for (int g = 0; g < growth_iters; ++g) {
    masses.col(g) = growth;
    plan = solve(cost, growth, lambda1, lambda2, epsilon, epsilon0, tau, batch_size,
                 tolerance, max_iter, fixed, scaling_iter, inner_iter_max, extra_iter, prior, recovered);
    growth = arma::sum(plan, 1);
    if (!growth.is_finite() || growth.min() <= 0 || arma::sum(plan, 0).min() <= 0)
      Rcpp::stop("Overflow in Waddington-OT: invalid transport mass. Check the input scale and iteration limit.");
    masses.col(g + 1) = growth;
    if (g + 1 < growth_iters) plan.reset();
  }
  if (recovered) Rcpp::warning("Waddington-OT recovered from numerical overflow; inspect the transport fit");
  return Rcpp::List::create(Rcpp::_["plan"] = plan, Rcpp::_["growth"] = masses);
}

namespace {
struct LegacyNormals {
  std::mt19937 rng{58951};
  bool cached = false;
  double cache = 0.;
  double uniform() {
    const auto hi = rng() >> 5;
    const auto lo = rng() >> 6;
    return (hi * 67108864. + lo) / 9007199254740992.;
  }
  double normal() {
    if (cached) { cached = false; return cache; }
    double x, y, z;
    do {
      x = 2. * uniform() - 1.;
      y = 2. * uniform() - 1.;
      z = x*x + y*y;
    } while (z >= 1. || z == 0.);
    const double k = std::sqrt(-2. * std::log(z) / z);
    cached = true;
    cache = k*x;
    return k*y;
  }
};
mat lu_basis(const mat& from) {
  mat l, u;
  if (!arma::lu(l,u,from)) Rcpp::stop("Waddington-OT PCA LU failed");
  return l;
}
mat wot_coords(mat data, int requested) {
  const auto cells = data.n_rows, genes = data.n_cols;
  if (requested < 1 || static_cast<arma::uword>(requested) > genes) return data;
  const arma::uword n = std::min(cells, static_cast<arma::uword>(requested));
  data.each_row() -= arma::mean(data, 0);
  data.each_col() -= arma::mean(data, 1);
  mat u, v;
  vec d;
  if (genes >= 10*cells && cells <= 1000) {
    mat eigenvectors;
    if (!arma::eig_sym(d,eigenvectors,data*data.t())) Rcpp::stop("Waddington-OT eigenvalue decomposition failed");
    mat coords = arma::fliplr(eigenvectors.tail_cols(n));
    coords.each_row() %= arma::sqrt(arma::clamp(arma::reverse(d.tail(n)),0.,R_PosInf)).t();
    return coords;
  }
  if (std::max(cells,genes) > 500 && n < .8*std::min(cells,genes)) {
    const bool transpose = cells <= genes;
    const mat big = transpose ? mat(data.t()) : data;
    const int iterations = n < .1*std::min(cells,genes) ? 7 : 4;
    LegacyNormals gen;
    mat sample(big.n_cols,n+10);
    for (arma::uword i=0; i<sample.n_rows; ++i)
      for (arma::uword j=0; j<sample.n_cols; ++j) sample(i,j)=gen.normal();
    for (int i=0;i<iterations;++i) {
      sample=lu_basis(big*sample);
      sample=lu_basis(big.t()*sample);
    }
    mat q, r;
    if (!arma::qr_econ(q,r,big*sample) || !arma::svd_econ(u,d,v,q.t()*big))
      Rcpp::stop("Waddington-OT randomized PCA failed");
    mat coords = transpose ? mat(v.head_cols(n)) : mat(q*u.head_cols(n));
    coords.each_row() %= d.head(n).t();
    return coords;
  }
  if (!arma::svd_econ(u,d,v,data,'l')) Rcpp::stop("Waddington-OT PCA failed");
  mat coords = u.head_cols(n);
  coords.each_row() %= d.head(n).t();
  return coords;
}
}

// [[Rcpp::export(rng = false)]]
arma::mat cellrank_wot_cost_cpp(const arma::mat& x, const arma::mat& y, int n=30) {
  const mat coords=wot_coords(arma::join_cols(x,y),n);
  const mat a=coords.head_rows(x.n_rows), b=coords.tail_rows(y.n_rows);
  mat cost(a.n_rows,b.n_rows);
  for (arma::uword j=0;j<b.n_rows;++j)
    for (arma::uword i=0;i<a.n_rows;++i)
      cost(i,j)=arma::accu(arma::square(a.row(i)-b.row(j)));
  const double med=arma::median(arma::vectorise(cost));
  if (!(med>0)) Rcpp::stop("Waddington-OT cost matrix has nonpositive median");
  return cost/med;
}

// [[Rcpp::export(rng = false)]]
SEXP cellrank_temporal_transition_cpp(const Rcpp::List& maps, const Rcpp::List& groups, int n,
  const Rcpp::List& within, const Rcpp::NumericVector& weights, bool terminal_uniform,
  const std::string& threshold_mode, double percentile=0.0, bool sparse_output=false) {
  if (groups.size()!=maps.size()+1 || maps.size()<1 || n<2 ||
      (within.size() && within.size()!=groups.size()) || (weights.size() && weights.size()!=groups.size()))
    Rcpp::stop("Temporal transport requires aligned adjacent time groups");
  if (threshold_mode!="auto" && threshold_mode!="auto_local" && threshold_mode!="none" && threshold_mode!="percentile")
    Rcpp::stop("Unknown temporal transport threshold");
  if (threshold_mode=="percentile" && !(percentile>=0 && percentile<=100))
    Rcpp::stop("Temporal transport percentile must be between 0 and 100");
  const bool auto_global=threshold_mode=="auto", local=threshold_mode=="auto_local";
  std::vector<double> cut(maps.size());
  double global=R_PosInf;
  for (int k=0; k<maps.size(); ++k) {
    Rcpp::NumericMatrix map=Rcpp::as<Rcpp::NumericMatrix>(maps[k]);
    const mat c(map.begin(),map.nrow(),map.ncol(),false,true);
    const Rcpp::IntegerVector source(groups[k]), target(groups[k+1]);
    if (!c.n_rows || !c.n_cols || c.n_rows!=source.size() || c.n_cols!=target.size() ||
        !c.is_finite() || c.min()<0.)
      Rcpp::stop("Invalid temporal transport map");
    if (auto_global || local) {
      cut[k]=arma::min(arma::max(c,1));
      global=std::min(global,cut[k]);
    } else if (threshold_mode=="percentile") {
      const double pos=(percentile/100.)*(c.n_elem-1);
      const auto i=static_cast<arma::uword>(pos), j=static_cast<arma::uword>(std::ceil(pos));
      vec values=arma::vectorise(c);
      std::nth_element(values.begin(),values.begin()+j,values.end());
      const double high=values[j], low=i==j ? high : *std::max_element(values.begin(),values.begin()+j);
      const double t=pos-i, d=high-low;
      cut[k]=t<.5 ? low+t*d : high-(1.-t)*d;
    }
  }
  if (auto_global) std::fill(cut.begin(),cut.end(),global);
  mat out;
  struct Edge { int row, col; double value; };
  std::vector<Edge> edges;
  const double sparse_limit=std::min(static_cast<double>(n)*n/16., static_cast<double>(INT_MAX));
  if (!sparse_output) out.zeros(n,n);
  const auto add=[&](int row,int col,double value) {
    if (sparse_output) {
      if (value==0.) return;
      if (edges.size()<sparse_limit) {
        edges.push_back({row,col,value});
        return;
      }
      out.zeros(n,n);
      for (const auto& edge : edges) out(edge.row,edge.col)=edge.value;
      std::vector<Edge>().swap(edges);
      sparse_output=false;
    }
    out(row,col)=value;
  };
  std::vector<bool> seen(n,false);
  for (int k=0; k<groups.size(); ++k) {
    const Rcpp::IntegerVector ids(groups[k]);
    const bool final=k==maps.size(), has_within=within.size()&&!Rf_isNull(within[k]);
    for (const int id : ids) {
      if (id<1 || id>n || seen[id-1]) Rcpp::stop("Temporal transport cell indices are invalid");
      seen[id-1]=true;
      if (final && !has_within) {
        if (terminal_uniform) for (const int j : ids) {
          if (j<1 || j>n) Rcpp::stop("Temporal transport cell indices are invalid");
          add(id-1,j-1,1./ids.size());
        } else add(id-1,id-1,1.);
      }
    }
    if (has_within) {
      const auto graph=Rcpp::as<arma::sp_mat>(within[k]);
      const double weight=final ? 1. : (weights.size() ? weights[k] : 0.);
      if (graph.n_rows!=ids.size() || graph.n_cols!=ids.size() || !graph.is_finite() ||
          graph.min()<0 || !std::isfinite(weight) || weight<0 || weight>1)
        Rcpp::stop("Invalid within-time transition block");
      for (auto it=graph.begin(); it!=graph.end(); ++it)
        add(ids[it.row()]-1,ids[it.col()]-1,weight*(*it));
    }
  }
  if (std::find(seen.begin(),seen.end(),false)!=seen.end()) Rcpp::stop("Temporal transport time groups omit cells");
  int repaired=0;
  for (int k=0; k<maps.size(); ++k) {
    Rcpp::NumericMatrix map=Rcpp::as<Rcpp::NumericMatrix>(maps[k]);
    const mat c(map.begin(),map.nrow(),map.ncol(),false,true);
    const Rcpp::IntegerVector source(groups[k]), target(groups[k+1]);
    const double cutoff=cut[k], cross=weights.size() ? 1.-weights[k] : 1.;
    std::vector<double> totals(c.n_rows,0.);
    for (arma::uword j=0; j<c.n_cols; ++j) {
      const double* column=c.colptr(j);
      for (arma::uword i=0; i<c.n_rows; ++i) if (column[i]>=cutoff) totals[i]+=column[i];
    }
    std::vector<arma::uword> empty;
    for (arma::uword i=0; i<c.n_rows; ++i) {
      if (!std::isfinite(totals[i])) Rcpp::stop("Temporal transport row mass is nonfinite");
      if (totals[i]==0.) empty.push_back(i);
    }
    for (arma::uword j=0; j<c.n_cols; ++j) {
      const double* column=c.colptr(j);
      for (arma::uword i=0; i<c.n_rows; ++i)
        if (totals[i]>0. && column[i]>=cutoff)
          add(source[i]-1,target[j]-1,cross*(column[i]/totals[i]));
    }
    if (empty.size()==1 && empty.front()==0) {
      const int id=source[0]-1;
      mat row;
      if (sparse_output) {
        row.zeros(1,n);
        for (const auto& edge : edges) if (edge.row==id) row(0,edge.col)=edge.value;
      }
      const double within_mass=sparse_output ? arma::accu(row.row(0)) : arma::accu(out.row(id));
      if (!(within_mass>0.)) Rcpp::stop("Temporal transport map has a single empty first source row");
      if (sparse_output) {
        for (auto& edge : edges) if (edge.row==id) edge.value/=within_mass;
      } else out.row(id)/=within_mass;
    } else {
      for (const auto i : empty)
        for (arma::uword j=0; j<c.n_cols; ++j) add(source[i]-1,target[j]-1,cross/c.n_cols);
      repaired+=empty.size();
    }
  }
  if (repaired) Rcpp::warning("Assigned uniform weights to %d empty temporal transport row(s)", repaired);
  if (!sparse_output) return Rcpp::wrap(out);
  arma::umat coords(2,edges.size());
  vec values(edges.size());
  for (std::size_t i=0; i<edges.size(); ++i) {
    coords(0,i)=edges[i].row;
    coords(1,i)=edges[i].col;
    values[i]=edges[i].value;
  }
  return Rcpp::wrap(arma::sp_mat(coords,values,n,n,true,true));
}

// [[Rcpp::export(rng = false)]]
SEXP cellrank_wot_transition_cpp(const Rcpp::List& maps, const Rcpp::List& groups, int n, bool sparse_output=false) {
  return cellrank_temporal_transition_cpp(maps, groups, n, Rcpp::List(), Rcpp::NumericVector(), false, "auto", 0., sparse_output);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List wot_populations_cpp(const Rcpp::List& maps, const Rcpp::List& groups,
                               int n, int from, int to, const arma::mat& source,
                               const arma::mat& target, bool coupling) {
  std::vector<mat> plans;
  plans.reserve(maps.size());
  for (int i = 0; i < maps.size(); ++i) {
    Rcpp::NumericMatrix map(maps[i]);
    plans.emplace_back(map.begin(), map.nrow(), map.ncol(), false, true);
  }
  const auto normalise_columns = [](mat x) {
    x.each_row() /= arma::sum(x, 0);
    return x;
  };
  const auto put = [&](mat& x, const mat& block, int day) {
    const Rcpp::IntegerVector ids(groups[day]);
    for (int i = 0; i < ids.size(); ++i) x.row(ids[i] - 1) = block.row(i);
  };
  mat trajectory(n, source.n_cols);
  const mat start = normalise_columns(source);
  put(trajectory, start, from);
  mat p = start;
  mat fate(n, source.n_cols, arma::fill::zeros);
  mat q = source;
  put(fate, q, from);
  for (int i = from - 1; i >= 0; --i) {
    const mat& a = plans[i];
    p = normalise_columns(a * p);
    q = a * q;
    mat probability = q;
    probability.each_col() /= arma::sum(q, 1);
    put(trajectory, p, i);
    put(fate, probability, i);
  }
  p = start;
  for (int i = from; i < maps.size(); ++i) {
    p = normalise_columns(plans[i].t() * p);
    put(trajectory, p, i + 1);
  }
  Rcpp::List out = Rcpp::List::create(Rcpp::Named("trajectory") = trajectory,
                                     Rcpp::Named("fates") = fate);
  if (to >= from) {
    q = target;
    for (int i = to - 1; i >= from; --i) q = plans[i] * q;
    mat transition = source.t() * q;
    transition /= arma::accu(transition);
    out["transition"] = transition;
    if (coupling) {
      mat a = plans[from];
      for (int i = from + 1; i < to; ++i) a = a * plans[i];
      out["coupling"] = a;
    }
  }
  return out;
}
