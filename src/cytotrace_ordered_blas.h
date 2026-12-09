#ifndef SCOP_CYTOTRACE_ORDERED_BLAS_H
#define SCOP_CYTOTRACE_ORDERED_BLAS_H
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
#include <cstring>
#include <dlfcn.h>
#include <limits.h>
#include <stdlib.h>
#endif

inline bool cytotrace_ordered_blas() {
#ifdef CYTOTRACE_ORDERED_BLAS
  Dl_info symbol;
  if (!dladdr(reinterpret_cast<const void*>(F77_CALL(dgemv)), &symbol) ||
      !symbol.dli_fname) return false;
  char path[PATH_MAX];
  const char* resolved = realpath(symbol.dli_fname, path);
  return resolved &&
    std::strcmp(resolved, "/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1") == 0;
#else
  return false;
#endif
}
#endif
