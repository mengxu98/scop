#pragma once

namespace {
List grouped_sparse_stats(Function read, int blocks, IntegerVector groups, int levels,
                          int rows, bool moments, double threshold, bool inverse) {
    if (levels < 1 || rows < 1 || blocks < 1 || !R_finite(threshold) || threshold < 0)
        stop("Invalid grouped statistic dimensions or threshold.");
    NumericMatrix values(rows, levels), counts(rows, levels);
    NumericMatrix variance(moments ? rows : 0, levels);
    IntegerVector sizes(levels);
    NumericMatrix partial(moments ? 0 : rows, levels);
    const int step = std::max(1, std::min(16384, 32000000 / rows));
    R_xlen_t col = 0;
    for (int k = 0; k < blocks; ++k) {
        checkUserInterrupt();
        S4 x = read(k + 1);
        IntegerVector dim = x.slot("Dim"), p = x.slot("p"), i = x.slot("i");
        NumericVector data = x.slot("x");
        if (dim.size() != 2 || dim[0] != rows || dim[1] < 0 ||
            p.size() != static_cast<R_xlen_t>(dim[1]) + 1 || p[0] ||
            p[dim[1]] != data.size() || data.size() != i.size() ||
            dim[1] > groups.size() - col) stop("Inconsistent grouped sparse block.");
        for (int j = 0; j < dim[1]; ++j, ++col) {
            int group = groups[col];
            if (group < 1 || group > levels || p[j] > p[j+1] || p[j+1] > i.size())
                stop("Invalid group or column pointer.");
            --group;
            ++sizes[group];
            const R_xlen_t offset = static_cast<R_xlen_t>(group) * rows;
            for (int z = p[j]; z < p[j+1]; ++z) {
                if (i[z] < 0 || i[z] >= rows || !R_finite(data[z]))
                    stop("Invalid sparse row or non-finite expression.");
                const double v = data[z];
                const R_xlen_t pos = offset + i[z];
                if (moments) {
                    double delta = v - values[pos];
                    values[pos] += delta / (++counts[pos]);
                    variance[pos] += delta * (v - values[pos]);
                } else if (v > threshold) {
                    ++counts[pos];
                    partial[pos] += inverse ? std::expm1(v) : v;
                }
            }
            if (!moments && sizes[group] % step == 0) {
                for (int r = 0; r < rows; ++r) {
                    values[offset+r] += partial[offset+r];
                    partial[offset+r] = 0;
                }
            }
        }
    }
    if (!moments) {
        for (R_xlen_t r = 0; r < values.size(); ++r) values[r] += partial[r];
    }
    if (col != groups.size()) stop("Group count differs from column count.");
    if (moments) {
        for (int g = 0; g < levels; ++g) {
            const double n = sizes[g];
            if (n < 2) stop("Grouped variance requires at least two observations.");
            for (int r = 0; r < rows; ++r) {
                const double rate = counts(r,g) / n;
                const double m = values(r,g);
                variance(r,g) = (variance(r,g) + m * m * rate * (n - counts(r,g))) / (n - 1);
                values(r,g) = m * rate;
            }
        }
    }
    return List::create(_["values"] = values, _["counts"] = counts,
                        _["variance"] = variance, _["sizes"] = sizes);
}
}

namespace {
S4 join_sparse_rows(List parts, IntegerVector widths, int rows) {
    if (parts.size() != widths.size() || rows < 1) stop("Invalid reference dimensions.");
    int columns = 0;
    R_xlen_t nnz = 0;
    for (int k = 0; k < parts.size(); ++k) {
        List part = parts[k];
        IntegerVector index = part["index"];
        if (widths[k] < 1 || widths[k] >= INT_MAX - columns ||
            index.size() > INT_MAX - nnz) stop("Reference slice exceeds dgCMatrix capacity.");
        columns += widths[k];
        nnz += index.size();
    }
    IntegerVector p(columns + 1), i(no_init(nnz));
    NumericVector x(no_init(nnz));
    int base = 0;
    for (int k = 0; k < parts.size(); ++k) {
        checkUserInterrupt();
        List part = parts[k];
        IntegerVector counts = part["counts"], index = part["index"];
        NumericVector data = part["values"];
        if (counts.size() != rows || index.size() != data.size()) stop("Invalid reference block.");
        for (int j : index) {
            if (j < 0 || j >= widths[k]) stop("Invalid reference cell index.");
            ++p[base + j + 1];
        }
        const int end = base + widths[k];
        for (int j = base; j < end; ++j) p[j+1] += p[j];
        int offset = 0;
        for (int r = 0; r < rows; ++r) {
            if (counts[r] < 0 || counts[r] > index.size() - offset) stop("Invalid reference row length.");
            const int next = offset + counts[r];
            int previous = -1;
            for (; offset < next; ++offset) {
                const int cell = index[offset];
                if (cell <= previous) stop("Unsorted reference cell indices.");
                previous = cell;
                const int at = p[base + cell]++;
                i[at] = r;
                x[at] = data[offset];
            }
        }
        if (offset != index.size()) stop("Inconsistent reference block length.");
        base = end;
    }
    for (int j = columns; j > 0; --j) p[j] = p[j-1];
    p[0] = 0;
    S4 result("dgCMatrix");
    result.slot("Dim") = IntegerVector::create(rows, columns);
    result.slot("p") = p;
    result.slot("i") = i;
    result.slot("x") = x;
    return result;
}
}

namespace {
template<typename T>
List ordered_group_impl(Function read, int rows, IntegerVector groups, int levels,
                        bool variance, bool totals) {
    if (levels < 1 || rows < 1 || groups.size() < 1 || groups.size() > INT_MAX)
        stop("Invalid group dimensions.");
    IntegerVector sizes(levels);
    for (int g : groups) {
        if (g < 1 || g > levels) stop("Invalid group index.");
        ++sizes[g-1];
    }
    NumericMatrix means(rows, levels), vars(variance ? rows : 0, levels);
    IntegerMatrix stored(rows, levels);
    std::vector<T> accum(means.size());
    for (int pass = 0; pass <= static_cast<int>(variance); ++pass) {
        visit_count_columns(read, rows, groups.size(), [&](int col, int a, int b,
                                                        const int* i, const double* v) {
            const R_xlen_t offset = static_cast<R_xlen_t>(groups[col] - 1) * rows;
            for (int t = a; t < b; ++t) {
                const R_xlen_t pos = offset + i[t];
                if (pass == 0) {
                    accum[pos] += v[t];
                    ++stored[pos];
                } else {
                    const T delta = v[t] - means[pos];
                    accum[pos] += delta * delta;
                }
            }
        }, true);
        for (int g = 0; g < levels; ++g) {
            const int n = sizes[g];
            if (!n) stop("Empty group.");
            for (int i = 0; i < rows; ++i) {
                const R_xlen_t pos = static_cast<R_xlen_t>(g) * rows + i;
                if (pass == 0) {
                    means[pos] = totals ? accum[pos] : accum[pos] / n;
                    accum[pos] = 0;
                } else {
                    const double weighted = (n - stored[pos]) * means[pos];
                    vars[pos] = n > 1 ? (accum[pos] + weighted * means[pos]) / (n - 1) : NA_REAL;
                }
            }
        }
    }
    return List::create(_["means"] = means, _["variance"] = vars,
                        _["stored"] = stored, _["sizes"] = sizes);
}

List ordered_group_rows(Function read, int rows, IntegerVector groups, int levels,
                        bool variance, bool totals) {
    if (variance) return ordered_group_impl<double>(read, rows, groups, levels, true, false);
    return ordered_group_impl<long double>(read, rows, groups, levels, false, totals);
}

NumericMatrix grouped_medians(Function read, IntegerVector groups, IntegerMatrix stored,
                              IntegerVector sizes) {
    const int rows = stored.nrow(), levels = stored.ncol();
    if (sizes.size() != levels || groups.size() > INT_MAX) stop("Invalid median group dimensions.");
    NumericMatrix medians(rows, levels);
    IntegerVector offset(stored.size(), -1);
    int total = 0;
    for (int g = 0; g < levels; ++g) {
        int n = sizes[g];
        if (n < 1) stop("Invalid median group size.");
        for (int i = 0; i < rows; ++i) {
            R_xlen_t pos = static_cast<R_xlen_t>(g) * rows + i;
            if (stored[pos] < 0 || stored[pos] > n) stop("Invalid median entry count.");
            if (stored[pos] >= n - stored[pos]) {
                if (n > (1 << 24) - total) stop("Median workspace exceeded.");
                offset[pos] = total;
                total += n;
            }
        }
    }
    std::vector<double> data(total);
    IntegerVector used(stored.size());
    visit_count_columns(read, rows, groups.size(), [&](int col, int a, int b,
                                                      const int* i, const double* v) {
        const int group = groups[col];
        if (group < 1 || group > levels) stop("Invalid median group.");
        const R_xlen_t base = static_cast<R_xlen_t>(group - 1) * rows;
        for (int t = a; t < b; ++t) {
            const R_xlen_t pos = base + i[t];
            if (offset[pos] < 0) continue;
            if (used[pos] >= stored[pos]) stop("Inconsistent median entry count.");
            data[offset[pos] + used[pos]++] = v[t];
        }
    }, true);
    for (R_xlen_t pos = 0; pos < stored.size(); ++pos) {
        if (offset[pos] < 0) continue;
        if (used[pos] != stored[pos]) stop("Incomplete median group.");
        const int n = sizes[pos / rows];
        auto first = data.begin() + offset[pos], mid = first + n / 2;
        std::nth_element(first, mid, first + n);
        medians[pos] = n % 2 ? *mid : (*mid + *std::max_element(first, mid)) / 2;
    }
    return medians;
}
}
