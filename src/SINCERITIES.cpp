#include <Rcpp.h>
#include <thisutils/log_message.h>
using namespace Rcpp;
// [[Rcpp::export(rng = false)]]
NumericMatrix sincerities_predict_singleton_cpp(NumericVector x, S4 beta, NumericVector a0,
  IntegerVector l, IntegerVector r, NumericVector frac) {
  IntegerVector dims = beta.slot("Dim");
  IntegerVector p = beta.slot("p"), i = beta.slot("i");
  if (dims[0] != x.size() || dims[1] != a0.size() ||
      l.size() != frac.size() || r.size() != frac.size()) {
    thisutils::log_message("Invalid SINCERITIES prediction dimensions", "error");
  }
  NumericVector data=beta.slot("x");
  NumericMatrix out(1,frac.size());
  for(R_xlen_t j=0;j<frac.size();++j) {
    const int left = l[j], right = r[j];
    if (left < 1 || left > dims[1] || right < 1 || right > dims[1]) {
      thisutils::log_message("Invalid SINCERITIES prediction indices", "error");
    }
    const int a=left-1,b=right-1;
    const double w=frac[j],v=1-w;
    const volatile double a_left=a0[a]*w, a_right=a0[b]*v;
    double acc=0.0;
    acc+=a_left+a_right;
    int u=p[a], y=p[b];
    const int ue=p[a+1], ye=p[b+1];
    while(u<ue || y<ye) {
      const int g=(y==ye || (u<ue && i[u]<=i[y])) ? i[u] : i[y];
      double co=0;
      if(u<ue && i[u]==g) {
        const volatile double v_left=data[u++]*w;
        co=v_left;
      }
      if(y<ye && i[y]==g) {
        const volatile double v_right=data[y++]*v;
        co+=v_right;
      }
      if(co!=0) {
        const volatile double step=co*x[g];
        acc+=step;
      }
    }
    out(0,j)=acc;
  }
  return out;
}
