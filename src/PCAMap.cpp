#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <algorithm>

using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
NumericMatrix pcamap_scale_sparse_cpp(const S4& x, const NumericVector& center,
                                      const NumericVector& scale) {
  IntegerVector dims = x.slot("Dim");
  IntegerVector p = x.slot("p");
  IntegerVector i = x.slot("i");
  NumericVector values = x.slot("x");
  if (dims.size() != 2 || dims[0] < 1 || dims[1] < 1 ||
      center.size() != dims[1] || scale.size() != dims[1] ||
      p.size() != static_cast<R_xlen_t>(dims[1]) + 1 ||
      i.size() != values.size() || p[0] != 0 || p[dims[1]] != i.size()) {
    thisutils::log_message("PCA scaling received inconsistent sparse matrix dimensions", "error");
  }
  const int observations = dims[0], features = dims[1];
  NumericMatrix out(no_init(observations, features));
  double* column = out.begin();
  for (int feature = 0; feature < features; ++feature, column += observations) {
    if ((feature & 127) == 0) checkUserInterrupt();
    const double mean = center[feature], sd = scale[feature];
    std::fill(column, column + observations, (0.0 - mean) / sd);
    const int begin = p[feature], end = p[feature + 1];
    if (begin < 0 || end < begin || end > i.size()) {
      thisutils::log_message("PCA scaling received invalid sparse column pointers", "error");
    }
    for (int j = begin; j < end; ++j) {
      const int row = i[j];
      if (row < 0 || row >= observations) {
        thisutils::log_message("PCA scaling received an invalid sparse row index", "error");
      }
      column[row] = (values[j] - mean) / sd;
    }
  }
  List axes = x.slot("Dimnames");
  if (!Rf_isNull(axes[0]) || !Rf_isNull(axes[1])) out.attr("dimnames") = axes;
  out.attr("scaled:center") = center;
  out.attr("scaled:scale") = scale;
  return out;
}
