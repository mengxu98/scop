// [[Rcpp::depends(RcppEigen, RSpectra)]]
#include <RcppEigen.h>

#if defined(__linux__) && defined(__x86_64__) && !defined(__AVX__) && !defined(__FMA__) && !defined(__FAST_MATH__)
#include <features.h>
#ifdef __GLIBC__
#if __GLIBC_PREREQ(2, 34)
#define CYTOTRACE_ORDERED_BLAS
#endif
#endif
#endif

#ifdef CYTOTRACE_ORDERED_BLAS
#include <R_ext/BLAS.h>
#include <RMatOp/MatProd.h>
#include <SymEigs.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <dlfcn.h>
#include <emmintrin.h>
#include <limits.h>
#include <stdlib.h>

namespace {

using Vec = Eigen::VectorXd;
using ConstVec = Eigen::Map<const Vec>;
using MapVec = Eigen::Map<Vec>;

bool cytotrace_ordered_blas() {
  Dl_info symbol;
  if (!dladdr(reinterpret_cast<const void*>(F77_CALL(dgemv)), &symbol) ||
      !symbol.dli_fname) return false;
  char path[PATH_MAX];
  const char* resolved = realpath(symbol.dli_fname, path);
  return resolved &&
    std::strcmp(resolved, "/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1") == 0;
}

class CytoTraceWidePCA : public MatProd {
  const double* matrix;
  const ConstVec center;
  const int nr,nc;
  Vec weights;
public:
  CytoTraceWidePCA(const Rcpp::NumericMatrix& A,const Rcpp::NumericVector& ctr):
     matrix(A.begin()),center(ctr.begin(),A.ncol()),nr(A.nrow()),nc(A.ncol()),weights(nc) {}
  int rows() const {return nr;}
  int cols() const {return nr;}
  void perform_op(const double* x,double* y) {
    const double total=ConstVec(x,nr).sum();
    std::fill(y,y+nr,0.0);
    int col=0;
    for(;col<=nc-4;col+=4) {
      const double* p0=matrix+static_cast<std::size_t>(nr)*col;
      const double* p1=p0+nr,*p2=p1+nr,*p3=p2+nr;
      __m128d a=_mm_setzero_pd(), b=a;
      for(int i=0;i<nr;++i) {
        __m128d z=_mm_set1_pd(x[i]);
        a=_mm_add_pd(a,_mm_mul_pd(_mm_set_pd(p1[i],p0[i]),z));
        b=_mm_add_pd(b,_mm_mul_pd(_mm_set_pd(p3[i],p2[i]),z));
      }
      _mm_storeu_pd(weights.data()+col,a);
      _mm_storeu_pd(weights.data()+col+2,b);
      weights.segment(col,4).noalias()-=total*center.segment(col,4);
      const double* w=weights.data()+col;
      if(w[0]==0.0 || w[1]==0.0 || w[2]==0.0 || w[3]==0.0) {
        for(int j=0;j<4;++j) if(w[j]!=0.0) {
          const double* p=p0+static_cast<std::size_t>(nr)*j;
          for(int i=0;i<nr;++i) y[i]+=p[i]*w[j];
        }
      } else {
        const __m128d w0=_mm_set1_pd(w[0]),w1=_mm_set1_pd(w[1]);
        const __m128d w2=_mm_set1_pd(w[2]),w3=_mm_set1_pd(w[3]);
        int i=0;
        for(;i+1<nr;i+=2) {
          __m128d dest=_mm_loadu_pd(y+i);
          dest=_mm_add_pd(dest,_mm_mul_pd(_mm_loadu_pd(p0+i),w0));
          dest=_mm_add_pd(dest,_mm_mul_pd(_mm_loadu_pd(p1+i),w1));
          dest=_mm_add_pd(dest,_mm_mul_pd(_mm_loadu_pd(p2+i),w2));
          dest=_mm_add_pd(dest,_mm_mul_pd(_mm_loadu_pd(p3+i),w3));
          _mm_storeu_pd(y+i,dest);
        }
        if(i<nr) {
          y[i]+=p0[i]*w[0]; y[i]+=p1[i]*w[1]; y[i]+=p2[i]*w[2]; y[i]+=p3[i]*w[3];
        }
      }
    }
    const int rest=nc-col,inc=1;
    const double zero=0,one=1;
    if(rest>0) {
      const double* tail=matrix+static_cast<std::size_t>(nr)*col;
      F77_CALL(dgemv)("T",&nr,&rest,&one,tail,&nr,x,&inc,&zero,weights.data()+col,&inc FCONE);
      weights.tail(rest).noalias()-=total*center.tail(rest);
      F77_CALL(dgemv)("N",&nr,&rest,&one,tail,&nr,weights.data()+col,&inc,&one,y,&inc FCONE);
    }
    MapVec(y,nr).array()-=center.dot(weights);
  }
  void perform_tprod(const double* x,double* y){perform_op(x,y);}
};

}
#endif

// [[Rcpp::export]]
SEXP cytotrace2_wide_pca_cpp(const Rcpp::NumericMatrix& scaled, int k) {
#ifdef CYTOTRACE_ORDERED_BLAS
  const int nrow = scaled.nrow(), ncol = scaled.ncol();
  if (nrow >= 3 && nrow <= ncol && k > 0 &&
      k < nrow && cytotrace_ordered_blas()) {
    Rcpp::Function col_means = Rcpp::Environment::base_env()["colMeans"];
    const Rcpp::NumericVector center = col_means(scaled);
    if (!ConstVec(center.begin(), center.size()).allFinite()) return R_NilValue;
    CytoTraceWidePCA op(scaled, center);
    Spectra::SymEigsSolver<double, Spectra::LARGEST_ALGE, MatProd>
      solver(&op, k, std::min(nrow, std::max(2 * k + 1, 20)));
    solver.init();
    if (solver.compute(1000, 1e-10) != k) return R_NilValue;
    const Vec values = solver.eigenvalues();
    Rcpp::NumericVector d(k);
    for (int i = 0; i < k; ++i) d[i] = std::sqrt(values[i]);
    return Rcpp::List::create(
      Rcpp::Named("d") = d, Rcpp::Named("u") = solver.eigenvectors(k)
    );
  }
#endif
  return R_NilValue;
}
