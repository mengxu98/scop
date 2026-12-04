#include <RcppArmadillo.h>
#include <climits>
#include <random>
// [[Rcpp::depends(RcppArmadillo)]]
using arma::mat;
using arma::vec;

namespace {
double log_weight(double val) {
  return val == 0 ? -arma::datum::inf : std::log(val);
}
template <typename F> double lse(arma::uword n, F at) {
  double mx = -arma::datum::inf;
  for (arma::uword i=0; i<n; ++i) mx = std::max(mx, at(i));
  if (!std::isfinite(mx)) return mx;
  double z = 0.;
  for (arma::uword i=0; i<n; ++i) z += std::exp(at(i) - mx);
  return mx + std::log(z);
}

struct Sinkhorn {
  const mat& c;
  const vec& a;
  const vec& b;
  double unit, e, ta, tb, norm;
  vec la, lb, f, g, row_reduction, col_reduction;
  mat k;
  bool log_mode, parallel, row_current=false, col_current=false;
  Sinkhorn(const mat& c_,const vec& a_,const vec& b_,double scale,double eps,double s,double t,double ord,bool log,bool par):
    c(c_),a(a_),b(b_),unit(scale*eps),e(eps),ta(s),tb(t),norm(ord),la(a_),lb(b_),f(a_.n_elem),g(b_.n_elem),log_mode(log),parallel(par) {
    la.transform(log_weight); lb.transform(log_weight);
    k=arma::exp(-(c/unit));
    if (!log_mode) {f.ones(); g.ones();}
    else {f.zeros();g.zeros(); f.elem(arma::find(a==0)).fill(-arma::datum::inf); g.elem(arma::find(b==0)).fill(-arma::datum::inf);}
  }
  vec log_sums(const vec& z,bool transposed) const {
    const double shift=z.max();
    const vec offset=arma::exp(z-shift);
    vec sums;
    if (transposed) sums=k.t()*offset;
    else sums=k*offset;
    for(arma::uword j=0;j<sums.n_elem;++j) {
      if(sums[j]>=1e-280) sums[j]=std::log(sums[j])+shift;
      else sums[j]=lse(z.n_elem,[&](auto i){return z[i]-(transposed ? c(i,j) : c(j,i))/unit;});
    }
    return sums;
  }
  const vec& reduction(bool transpose) {
    vec& values = transpose ? col_reduction : row_reduction;
    bool& current = transpose ? col_current : row_current;
    if (!current) {
      if (log_mode) values = log_sums(transpose ? f : g, transpose);
      else if (transpose) values = k.t()*f;
      else values = k*g;
      current = true;
    }
    return values;
  }
  void step() {
    const vec& col = reduction(true);
    vec nextg = log_mode ? vec(tb*(lb-col)) : vec(arma::pow(b/col,tb));
    if (!parallel) { g=std::move(nextg); row_current=false; }
    const vec& row = reduction(false);
    if (log_mode) f=ta*(la-row);
    else f=arma::pow(a/row,ta);
    if (parallel) { g=std::move(nextg); row_current=false; }
    col_current=false;
  }
  vec f_potential() const {
    if (log_mode) return e*f;
    vec v=f; v.transform(log_weight); return e*v;
  }
  vec g_potential() const {
    if (log_mode) return e*g;
    vec v=g; v.transform(log_weight); return e*v;
  }
  vec gradient(const vec& marginal,const vec& u,double tau) const {
    if (tau == 1.) return marginal;
    vec ans(marginal.n_elem,arma::fill::zeros);
    const double rate=-(1.-tau)/tau;
    for (arma::uword i=0;i<ans.n_elem;++i)
      if (marginal[i] > 0.) ans[i]=marginal[i]*std::exp(rate*u[i]/e);
    return ans;
  }
  double error() {
    const vec& col_sums = reduction(true);
    const vec col=log_mode ? vec(arma::exp(g+col_sums)) : vec(g%col_sums);
    auto dist=[this](const vec& x) { return std::pow(arma::accu(arma::pow(arma::abs(x),norm)),1./norm); };
    if (ta==1. && tb==1. && !parallel) return dist(col-b);
    const vec& row_sums = reduction(false);
    const vec row=log_mode ? vec(arma::exp(f+row_sums)) : vec(f%row_sums);
    return dist(row-gradient(a,f_potential(),ta))+dist(col-gradient(b,g_potential(),tb));
  }
  mat transport() const {
    if (log_mode) {
      mat v=-(c/unit);
      v.each_col() += f;
      v.each_row() += g.t();
      v.transform([](double u){return std::exp(u);});
      return v;
    }
    mat out=k;
    out.each_col() %= f;
    out.each_row() %= g.t();
    return out;
  }
};
}

// [[Rcpp::export(rng = false)]]
Rcpp::List moscot_sinkhorn_cpp(const arma::mat& cost, const arma::vec& a, const arma::vec& b, double epsilon=0.05,
  double tau_a=0.95, double tau_b=1.0, double scale=1.0, double threshold=0.001,
  int max_iterations=2000,int min_iterations=0,int inner_iterations=10,bool lse_mode=true,
  bool parallel_dual_updates=false, double norm_error=1.0) {
  if (cost.n_rows != a.n_elem || cost.n_cols != b.n_elem || cost.is_empty() || !cost.is_finite() ||
      cost.min()<0 || !a.is_finite() || !b.is_finite() || a.min()<0 || b.min()<0 ||
      !(arma::accu(a)>0 && arma::accu(b)>0) || !(epsilon>0 && scale>0 && tau_a>0 && tau_a<=1 && tau_b>0 && tau_b<=1 &&
      threshold>0 && norm_error>=1) || max_iterations<1 || min_iterations<0 || min_iterations>max_iterations || inner_iterations<1)
    Rcpp::stop("Invalid inputs to full-rank moscot Sinkhorn");
  Sinkhorn fit(cost,a,b,scale,epsilon,tau_a,tau_b,norm_error,lse_mode,parallel_dual_updates);
  double err=R_PosInf;
  int n=0;
  const bool force=min_iterations==max_iterations;
  const long long limit=((static_cast<long long>(max_iterations)+
      (force ? 0 : inner_iterations-1))/inner_iterations)*inner_iterations;
  if (limit<1 || limit>INT_MAX || (force && limit!=max_iterations))
    Rcpp::stop("Invalid fixed Sinkhorn iteration batches");
  for (int i=0; i<limit; ++i) {
    fit.step(); n=i+1;
    if (n%inner_iterations==0) {
      if (n>=max_iterations || n>min_iterations) err=fit.error();
      if (!force && n>=min_iterations && (!std::isfinite(err) || err<threshold)) break;
      Rcpp::checkUserInterrupt();
    }
  }
  return Rcpp::List::create(Rcpp::_["plan"]=fit.transport(),Rcpp::_["f"]=fit.f_potential(),
    Rcpp::_["g"]=fit.g_potential(),Rcpp::_["error"]=err,Rcpp::_["iterations"]=n,
    Rcpp::_["converged"]=std::isfinite(err)&&err<threshold);
}

// [[Rcpp::export(rng = false)]]
arma::mat moscot_pca_cpp(const arma::mat& data, int n_pcs) {
  if (n_pcs<1 || static_cast<arma::uword>(n_pcs)>=std::min(data.n_rows,data.n_cols))
    Rcpp::stop("n_comps must be below both point-cloud dimensions");
  mat centered=data;
  centered.each_row() -= arma::mean(centered,0);
  vec d;
  mat u,v;
  if (!arma::svd_econ(u,d,v,centered,'l')) Rcpp::stop("Temporal local PCA SVD failed");
  if (d[n_pcs-1]-d[n_pcs] <= 1e-9*d[0])
    Rcpp::stop("Temporal PCA cutoff contains tied singular values");
  mat coords=u.head_cols(n_pcs);
  coords.each_row() %= d.head(n_pcs).t();
  coords.transform([](double x){return static_cast<float>(x);});
  return coords;
}

// [[Rcpp::export(rng = false)]]
arma::mat moscot_sq_cost_cpp(const arma::mat& x, const arma::mat& y, bool local_pca=true, int n_pcs=30) {
  if (!x.n_rows || !y.n_rows || x.n_cols!=y.n_cols || x.n_cols<1 || !x.is_finite() || !y.is_finite() || n_pcs<1)
    Rcpp::stop("Invalid point clouds to moscot");
  const auto distances=[](const mat& a, const mat& b) {
    const vec sx=arma::sum(arma::square(a),1), sy=arma::sum(arma::square(b),1);
    mat cost=-2.*(a*b.t());
    cost.each_col() += sx;
    cost.each_row() += sy.t();
    return mat(arma::clamp(cost,0.,arma::datum::inf));
  };
  if (!local_pca || x.n_cols<=static_cast<arma::uword>(n_pcs)) return distances(x,y);
  const mat coords=moscot_pca_cpp(arma::join_cols(x,y),n_pcs);
  return distances(coords.head_rows(x.n_rows),coords.tail_rows(y.n_rows));
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector moscot_birth_death_cpp(Rcpp::NumericVector proliferation,
                                                Rcpp::NumericVector apoptosis,
                                                double dt, double scaling, bool source,
                                                Rcpp::NumericVector beta, Rcpp::NumericVector delta) {
  const R_xlen_t n = std::max(proliferation.size(), apoptosis.size());
  const bool grow = proliferation.size(), die = apoptosis.size();
  if (!n || (grow && proliferation.size() != n) || (die && apoptosis.size() != n))
    Rcpp::stop("Invalid growth scores");
  const auto rate = [scaling](double x, const Rcpp::NumericVector& p) {
    return scaling != 0. ? x : p[1] + (p[0] - p[1]) / (1. + std::exp(-(4. / p[3]) * (x - p[2])));
  };
  Rcpp::NumericVector out(n);
  double total = 0.;
  for (R_xlen_t k = 0; k < n; ++k) {
    const double b = grow ? rate(proliferation[k], beta) : 0.;
    const double d = die ? rate(apoptosis[k], delta) : 0.;
    out[k] = std::exp((b - d) * dt / (scaling == 0. ? 1. : scaling));
    total += out[k];
  }
  if (!std::isfinite(total) || total <= 0.) Rcpp::stop("Invalid growth mass");
  if (!source) return Rcpp::NumericVector(n, 1. / n);
  return out / total;
}

// [[Rcpp::export(rng = false)]]
Rcpp::List moscot_scanpy_scores_cpp(Rcpp::S4 expr, const Rcpp::List& sets,
                                   const Rcpp::IntegerVector& pool, int bins,
                                   int size, bool controls_as_ref, double seed) {
  const Rcpp::IntegerVector dims=expr.slot("Dim"), i=expr.slot("i"), p=expr.slot("p");
  const Rcpp::NumericVector x=expr.slot("x");
  const int ng=dims[0], nc=dims[1], np=pool.size();
  if (ng<1 || nc<1 || np<1 || bins<2 || size<1 || !std::isfinite(seed) ||
      seed<0 || seed>4294967295. || seed!=std::trunc(seed))
    Rcpp::stop("Invalid Scanpy score settings");
  std::vector<double> means(ng);
  std::vector<int> count(ng,nc);
  for (R_xlen_t j=0;j<x.size();++j) {
    const float v=static_cast<float>(x[j]);
    if (std::isnan(v)) --count[i[j]];
    else means[i[j]]+=v;
  }
  for (int g=0;g<ng;++g) means[g]/=count[g];
  std::vector<int> order;
  order.reserve(np);
  const auto avg=[&](int a){return means[np==ng ? a : pool[a]-1];};
  std::vector<bool> in_pool(ng,false);
  for (int j=0;j<np;++j) {
    const int g=pool[j]-1;
    if (g<0 || g>=ng || in_pool[g]) Rcpp::stop("Invalid Scanpy gene pool");
    in_pool[g]=true;
    if (std::isfinite(avg(j))) order.push_back(j);
  }
  std::stable_sort(order.begin(),order.end(),[&](int a,int b){return avg(a)<avg(b);});
  const int width=static_cast<int>(std::nearbyint(static_cast<double>(order.size())/(bins-1)));
  std::vector<int> cut(ng,-1);
  int rank=1;
  for (size_t j=0;j<order.size();++j) {
    if (j && avg(order[j])!=avg(order[j-1])) rank=j+1;
    cut[pool[order[j]]-1]=width ? rank/width : 0;
  }
  std::vector<std::vector<int>> by_cut(width ? order.size()/width+1 : 1);
  for (int g : pool) if (cut[g-1]>=0) by_cut[cut[g-1]].push_back(g-1);

  Rcpp::NumericMatrix scores(nc,sets.size());
  Rcpp::List controls(sets.size());
  for (R_xlen_t k=0;k<sets.size();++k) {
    Rcpp::checkUserInterrupt();
    const Rcpp::IntegerVector genes(sets[k]);
    std::vector<unsigned char> type(ng,0);
    std::vector<bool> selected(by_cut.size(),false);
    for (const int g : genes) {
      if (g<1 || g>ng || type[g-1] || cut[g-1]<0)
        Rcpp::stop("Scored genes must have finite means and occur in the gene pool");
      selected[cut[g-1]]=true;
      type[g-1]=1;
    }
    std::mt19937 stream(static_cast<uint32_t>(seed));
    int nctrl=0;
    std::vector<int> control_ids;
    for (size_t j=0;j<selected.size();++j) {
      if (!selected[j]) continue;
      std::vector<int> candidates;
      for (int g : by_cut[j]) if (controls_as_ref || !type[g]) candidates.push_back(g);
      if (candidates.size()>static_cast<size_t>(size)) {
        for (uint32_t k=candidates.size()-1;k>0;--k) {
          uint32_t mask=k;
          mask|=mask>>1; mask|=mask>>2; mask|=mask>>4; mask|=mask>>8; mask|=mask>>16;
          uint32_t r;
          do { r=stream()&mask; } while(r>k);
          std::swap(candidates[k],candidates[r]);
        }
        candidates.resize(size);
      }
      for (const int g : candidates) if (!type[g]) {
        type[g]=2;
        control_ids.push_back(g+1);
        ++nctrl;
      }
    }
    if (!genes.size() || !nctrl) Rcpp::stop("No Scanpy control genes found for scoring");
    controls[k]=Rcpp::wrap(control_ids);
    for (int cell=0;cell<nc;++cell) {
      double marker_sum=0., ctrl_sum=0.;
      int marker_n=genes.size(), ctrl_n=nctrl;
      for (int j=p[cell];j<p[cell+1];++j) {
        const auto kind=type[i[j]];
        if (!kind) continue;
        const float v=static_cast<float>(x[j]);
        if (kind==1) {
          if (std::isnan(v)) --marker_n; else marker_sum+=v;
        } else {
          if (std::isnan(v)) --ctrl_n; else ctrl_sum+=v;
        }
      }
      scores(cell,k)=marker_sum/marker_n-ctrl_sum/ctrl_n;
    }
  }
  return Rcpp::List::create(Rcpp::_["scores"]=scores,Rcpp::_["controls"]=controls);
}
