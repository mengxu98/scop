#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

template<typename Acc>
NumericVector fwp_peak_change(NumericMatrix expr, NumericVector w, double weight_ss, bool integral) {
  const int n=expr.nrow(), m=expr.ncol();
  NumericVector out(n);
  if (n < 2 || w.size() != n) {
    thisutils::log_message("FWP requires one weight per expression feature", "error");
  }
  std::vector<double> weights_sq(n), centered_sq(n), products(n);
  for(int i=0;i<n;++i) weights_sq[i]=w[i]*w[i];
  for(int j=0;j<m;++j) {
    if(j%256==0) checkUserInterrupt();
    const double* x=expr.begin()+static_cast<R_xlen_t>(j)*n;
    Acc s=0, correction=0;
    for(int i=0;i<n;++i) s+=x[i];
    const bool finite=R_FINITE(static_cast<double>(s));
    if(finite) s/=n;
    else {
      s=0;
      for(int i=0;i<n;++i) s+=x[i]/n;
    }
    if (!integral && R_FINITE(static_cast<double>(s))) {
      if(finite) {
        for(int i=0;i<n;++i) correction+=x[i]-s;
        s+=correction/n;
      } else {
        for(int i=0;i<n;++i) correction+=(x[i]-s)/n;
        s+=correction;
      }
    }
    const double mean=s;
    Acc xy_acc=0, ss_acc=0;
    for(int i=0;i<n;++i) {
      const double v=x[i]-mean;
      products[i]=v*w[i];
      centered_sq[i]=v*v;
      xy_acc+=products[i];
      ss_acc+=centered_sq[i];
    }
    const double xy=xy_acc, ss=ss_acc;
    const double baseline=xy/std::sqrt(ss*weight_ss);
    const volatile double base_sq = baseline * baseline;
    const double denominator = (1 - base_sq) / (n - 1);
    for(int i=0;i<n;++i) {
      const double adjusted=(xy+products[i])/std::sqrt((ss+centered_sq[i])*(weight_ss+weights_sq[i]));
      const double influence=(adjusted-baseline)/denominator;
      if(influence>out[i]) out[i]=influence;
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
NumericVector fwp_peak_change_cpp(SEXP object, NumericVector w, double weight_ss, bool extended) {
  NumericMatrix expr = as<NumericMatrix>(object);
  const bool integral = TYPEOF(object) == INTSXP || TYPEOF(object) == LGLSXP;
  return extended ? fwp_peak_change<long double>(expr, w, weight_ss, integral) :
    fwp_peak_change<double>(expr, w, weight_ss, integral);
}
