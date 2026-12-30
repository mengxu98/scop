#pragma once

namespace {
NumericMatrix deconv_distances(NumericVector distances, CharacterVector ids) {
    const R_xlen_t n = ids.size();
    if (n > INT_MAX || (n && n > R_XLEN_T_MAX / n) ||
        distances.size() != n * (n - 1) / 2) stop("Invalid distance dimensions");
    NumericMatrix result(n, n);
    result.attr("dimnames") = List::create(ids, ids);
    double *out = REAL(result);
    const double *values = REAL(distances);
    R_xlen_t k = 0;
    for (R_xlen_t j = 0; j < n; ++j) {
        if ((j & 127) == 0) checkUserInterrupt();
        for (R_xlen_t i = j + 1; i < n; ++i) {
            out[j*n+i] = out[i*n+j] = values[k++];
        }
    }
    return result;
}

NumericMatrix deconv_means(Function read, IntegerVector labels, int groups, int rows) {
    if (rows < 1 || groups < 1 || groups > INT_MAX / 2 || labels.size() > INT_MAX)
        stop("Invalid reference dimensions");
    NumericMatrix means(rows, groups * 2);
    double *output = REAL(means);
    IntegerVector counts(groups);
    visit_count_columns(read, rows, labels.size(),
        [&](int col, int start, int end, const int *indices, const double *values) {
            const int id = labels[col];
            if (id < 1 || id > groups) stop("Invalid reference group");
            ++counts[id-1];
            for (int g = 0; g < groups; ++g) {
                const R_xlen_t offset = g + (g == id-1 ? 0 : groups);
                double *out = output + offset * rows;
                for (int k = start; k < end; ++k) out[indices[k]] += values[k];
            }
        });
    for (int j = 0; j < groups * 2; ++j) {
        const double n = j < groups ? counts[j] : labels.size() - counts[j-groups];
        if (n > 0) {
            double *out = REAL(means) + static_cast<R_xlen_t>(j) * rows;
            for (int r = 0; r < rows; ++r) out[r] /= n;
        }
    }
    return means;
}

NumericVector deconv_prediction(S4 x, IntegerVector cells) {
    IntegerVector dim = x.slot("Dim"), p = x.slot("p"), i = x.slot("i");
    NumericVector v = x.slot("x");
    if (dim.size() != 2 || dim[0] < 0 || dim[1] < 0 ||
        p.size() != dim[1] + 1LL || i.size() != v.size()) stop("Invalid reference matrix");
    NumericVector result(dim[0]);
    for (int j : cells) {
        if (j < 1 || j > dim[1] || p[j-1] < 0 || p[j-1] > p[j] || p[j] > i.size())
            stop("Invalid sampled reference cell");
        for (int k = p[j-1]; k < p[j]; ++k) {
            if (i[k] < 0 || i[k] >= dim[0]) stop("Invalid reference row");
            result[i[k]] += v[k];
        }
    }
    return result;
}
}
