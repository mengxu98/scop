#include <Rcpp.h>
#include <cmath>
template <typename Acc>
Rcpp::NumericVector chromvar_colsds(Rcpp::NumericMatrix x) {
  const int rows = x.nrow(), cols = x.ncol();
  Rcpp::NumericVector out(cols, NA_REAL);
  if (rows >= 2) {
    const double* p = REAL(x);
    for (int j = 0; j < cols; ++j, p += rows) {
      Acc sum = 0;
      bool missing = false;
      for (int i = 0; i < rows; ++i) {
        if (ISNAN(p[i])) { missing = true; break; }
        sum += p[i];
      }
      if (missing) continue;
      Acc center = sum / rows;
      if (R_FINITE(static_cast<double>(center))) {
        Acc correction = 0;
        for (int i = 0; i < rows; ++i) correction += p[i] - center;
        center += correction / rows;
      }
      const double center_d = static_cast<double>(center);
      Acc ss = 0;
      for (int i = 0; i < rows; ++i) {
        const Acc d = static_cast<Acc>(p[i]) - center_d;
        ss += d * d;
      }
      out[j] = std::sqrt(static_cast<double>(ss / (rows - 1)));
    }
  }
  Rcpp::RObject dn = x.attr("dimnames");
  if (!dn.isNULL()) {
    Rcpp::List dims(dn);
    if (dims.size() >= 2 && !Rf_isNull(dims[1])) out.attr("names") = dims[1];
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector chromvar_colsds_cpp(Rcpp::NumericMatrix x, bool use_long_double) {
  return use_long_double ? chromvar_colsds<long double>(x) : chromvar_colsds<double>(x);
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix chromvar_background_counts_cpp(Rcpp::S4 left, Rcpp::S4 counts) {
  const Rcpp::IntegerVector ldim=left.slot("Dim"), cdim=counts.slot("Dim");
  if (ldim[1] != cdim[0]) Rcpp::stop("non-conformable matrices");
  const Rcpp::IntegerVector lp=left.slot("p"), li=left.slot("i"), cp=counts.slot("p"), ci=counts.slot("i");
  const Rcpp::NumericVector lv=left.slot("x"), cv=counts.slot("x");
  Rcpp::NumericMatrix out(ldim[0],cdim[1]);
  const int* plp=INTEGER(lp);
  const int* pli=INTEGER(li);
  const int* pcp=INTEGER(cp);
  const int* pci=INTEGER(ci);
  const double* plv=REAL(lv);
  const double* pcv=REAL(cv);
  double* p=REAL(out);
  for (int cell=0;cell<cdim[1];++cell,p+=ldim[0]) {
    for (int k=pcp[cell];k<pcp[cell+1];++k) {
      const int b=pci[k];
      const double value=pcv[k];
      for (int a=plp[b];a<plp[b+1];++a) p[pli[a]]+=plv[a]*value;
    }
  }
  Rcpp::List ldn=left.slot("Dimnames"),cdn=counts.slot("Dimnames");
  if (!Rf_isNull(ldn[0]) || !Rf_isNull(cdn[1])) out.attr("dimnames")=Rcpp::List::create(ldn[0],cdn[1]);
  return out;
}
