#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <set>
#include "thread_utils.h"
using namespace Rcpp;

namespace {
template<class Visit>
void visit_sparse_blocks(int rows, int cols, int blocks, Function read, Visit visit) {
    if (rows < 1 || cols < 1 || blocks < 1 || blocks > cols)
        stop("Invalid sparse block dimensions");
    int offset = 0;
    for (int b = 0; b < blocks; ++b) {
        checkUserInterrupt();
        S4 block = read(b + 1);
        if (!block.is("dgCMatrix")) stop("Expected a dgCMatrix sparse matrix block");
        IntegerVector dims = block.slot("Dim"), p = block.slot("p"), i = block.slot("i");
        NumericVector x = block.slot("x");
        if (dims.size() != 2 || dims[0] != rows || dims[1] < 1 || dims[1] > cols - offset ||
            p.size() != static_cast<R_xlen_t>(dims[1]) + 1 || p[0] != 0 ||
            p[dims[1]] != x.size() || i.size() != x.size())
            stop("Invalid sparse matrix block");
        for (int c = 0; c < dims[1]; ++c) {
            if (p[c] > p[c + 1] || p[c + 1] > x.size()) stop("Invalid sparse matrix offsets");
            for (int j = p[c]; j < p[c + 1]; ++j) {
                if (static_cast<unsigned>(i[j]) >= static_cast<unsigned>(rows))
                    stop("Invalid sparse matrix row");
                visit(i[j], offset + c, x[j]);
            }
        }
        offset += dims[1];
    }
    if (offset != cols) stop("Incomplete sparse matrix blocks");
}

List row_moment_blocks(int rows, int cols, int blocks, Function read) {
    if (rows < 1) stop("Invalid feature count");
    NumericVector sums(rows), squares(rows);
    visit_sparse_blocks(rows, cols, blocks, read, [&](int row, int, double value) {
        const volatile double squared = value * value;
        sums[row] += value;
        squares[row] += squared;
    });
    return List::create(sums, squares);
}

NumericMatrix dense_blocks(int rows, int cols, int blocks, Function read, List labels, bool transpose) {
    if (rows < 1 || cols < 1 || blocks < 1 || blocks > cols || labels.size() != 2)
        stop("Invalid dense matrix dimensions");
    NumericMatrix out(transpose ? cols : rows, transpose ? rows : cols);
    visit_sparse_blocks(rows, cols, blocks, read, [&](int row, int col, double value) {
        const R_xlen_t index = transpose ?
            static_cast<R_xlen_t>(row) * cols + col :
            static_cast<R_xlen_t>(col) * rows + row;
        out[index] = value;
    });
    if (!Rf_isNull(labels[0]) || !Rf_isNull(labels[1])) out.attr("dimnames") = labels;
    return out;
}

List interval_pairs(IntegerVector qid, NumericVector qstart, NumericVector qend,
                    IntegerVector sid, NumericVector sstart, NumericVector send) {
    struct Event {
        int id;
        double position;
        int index;
        bool start;
        bool subject;
    };
    std::vector<Event> events;
    auto append = [&](IntegerVector id, NumericVector left, NumericVector right, bool subject) {
        if (id.size() != left.size() || id.size() != right.size() || id.size() > INT_MAX)
            stop("Invalid interval dimensions");
        for (int i = 0; i < id.size(); ++i) {
            if (!R_finite(left[i]) || !R_finite(right[i]) || left[i] >= right[i] || id[i] < 0)
                stop("Invalid half-open interval");
            if (!id[i]) continue;
            events.push_back({id[i], left[i], i+1, true, subject});
            events.push_back({id[i], right[i], i+1, false, subject});
        }
    };
    append(qid, qstart, qend, false);
    append(sid, sstart, send, true);
    std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
        if (a.id != b.id) return a.id < b.id;
        if (a.position != b.position) return a.position < b.position;
        return a.start < b.start;
    });
    std::set<int> active[2];
    std::vector<int> queries, subjects;
    size_t count = 0;
    for (const auto& e : events) {
        if (++count % 65536 == 0) checkUserInterrupt();
        auto& current = active[e.subject];
        if (!e.start) {
            current.erase(e.index);
            continue;
        }
        for (int other : active[!e.subject]) {
            queries.push_back(e.subject ? other : e.index);
            subjects.push_back(e.subject ? e.index : other);
        }
        current.insert(e.index);
    }
    return List::create(_["query"] = queries, _["subject"] = subjects);
}

List neighbor_summary(IntegerMatrix ids, NumericMatrix distances, IntegerVector k, int real) {
    int n = ids.nrow(), m = ids.ncol();
    if (n < 1 || m < 2 || distances.nrow() != n || distances.ncol() != m ||
        real < 1 || real >= n) stop("Invalid neighbor dimensions");
    for (int q : k) if (q < 1 || q > m) stop("Invalid neighborhood size");
    NumericVector weight(n), nearest(n), artificial(n), observed(n);
    IntegerVector first(n);
    NumericMatrix ratios(n, k.size());
    double smallest = R_PosInf, largest = 0;
    for (int i = 0; i < n; ++i) {
        double d = distances(i, 0);
        if (d > 0) smallest = std::min(smallest, d);
        largest = std::max(largest, d);
    }
    if (!R_finite(smallest)) stop("No positive nearest neighbor distance");
    std::vector<double> root(m), weights(m);
    std::vector<int> prefix(m);
    for (int j = 0; j < m; ++j) root[j] = std::sqrt(m - j - 1.0);
    for (int i = 0; i < n; ++i) {
        if (i % 8192 == 0) checkUserInterrupt();
        long double total = 0, score = 0;
        int count = 0;
        artificial[i] = observed[i] = 2 * largest;
        for (int j = 0; j < m; ++j) {
            int id = ids(i, j);
            double d = distances(i, j);
            if (id < 1 || id > n || !R_finite(d) || d < 0) stop("Invalid neighbor");
            if (d == 0) d = smallest;
            bool dbl = id > real;
            if (j == 0) { first[i] = dbl; nearest[i] = d; }
            if (dbl && count == 0) artificial[i] = d;
            if (!dbl && count == j) observed[i] = d;
            prefix[j] = (count += dbl);
            weights[j] = root[(i + static_cast<size_t>(n) * j) % m] / d;
            total += weights[j];
        }
        for (int j = 0; j < m; ++j)
            if (ids(i,j) > real) score += weights[j] / static_cast<double>(total);
        weight[i] = total == 0 ? R_NaN : static_cast<double>(score);
        for (R_xlen_t j = 0; j < k.size(); ++j)
            ratios(i,j) = static_cast<double>(prefix[k[j]-1]) / k[j];
    }
    return List::create(_["weighted"]=weight, _["distanceToNearest"]=nearest,
        _["distanceToNearestDoublet"]=artificial, _["distanceToNearestReal"]=observed,
        _["nearestClass"]=first, _["ratio"]=ratios);
}

NumericMatrix binary_discordance(IntegerVector ptr, IntegerVector idx, int rows, int real) {
    if (rows < 1 || rows > 500 || real < 1 || real >= ptr.size() || ptr[0] != 0)
        stop("Invalid binary matrix");
    NumericMatrix ans(rows, rows);
    std::vector<int> freq(rows);
    double* data = ans.begin();
    const int* indices = idx.begin();
    for (int c = 0; c < real; ++c) {
        if (c % 2048 == 0) checkUserInterrupt();
        if (ptr[c+1] < ptr[c] || ptr[c+1] > idx.size()) stop("Invalid offsets");
        for (int j = ptr[c]; j < ptr[c+1]; ++j) {
            int r = idx[j];
            if (r < 0 || r >= rows || (j > ptr[c] && idx[j-1] >= r)) stop("Invalid row");
            ++freq[r];
            double* column = data + r * rows;
            for (int t = ptr[c]; t < j; ++t) column[indices[t]] += 1.0;
        }
    }
    for (int j = 0; j < rows; ++j)
        for (int i = 0; i < j; ++i)
            ans(j,i) = ans(i,j) = double(freq[i]) + freq[j] - 2 * ans(i,j);
    return ans;
}
List grouped_links(NumericVector importance, IntegerVector group,
                   NumericVector probabilities, IntegerVector top) {
    const int n = importance.size();
    if (group.size() != n) stop("Invalid gene groups");
    std::vector<std::vector<double>> values(n);
    for (int i = 0; i < n; ++i) {
        if (group[i] < 1 || group[i] > n || !R_finite(importance[i]))
            stop("Invalid gene or importance");
        values[group[i]-1].push_back(importance[i]);
    }
    for (auto& v : values) std::sort(v.begin(), v.end());
    List result(probabilities.size() + top.size());
    std::vector<double> threshold(n);
    for (R_xlen_t k = 0; k < result.size(); ++k) {
        checkUserInterrupt();
        const bool quantile = k < probabilities.size();
        double p = quantile ? probabilities[k] : 0;
        int count = quantile ? 1 : top[k-probabilities.size()];
        if (!R_finite(p) || p < 0 || p > 1 || count < 1) stop("Invalid module cutoff");
        for (int g = 0; g < n; ++g) {
            const auto& v = values[g];
            if (v.empty()) continue;
            if (!quantile) {
                threshold[g] = v[std::max(0, static_cast<int>(v.size()) - count)];
                continue;
            }
            double index = 1.0 + (v.size()-1) * p;
            int lo = static_cast<int>(index) - 1;
            double f = index - (lo + 1);
            threshold[g] = v[lo];
            if (f > 0 && lo+1 < static_cast<int>(v.size()) && v[lo] != v[lo+1]) {
                volatile double left = (1.0-f) * v[lo];
                volatile double right = f * v[lo+1];
                threshold[g] = left + right;
            }
        }
        std::vector<int> keep;
        for (int i = 0; i < n; ++i) {
            double cutoff = threshold[group[i]-1];
            if (importance[i] > cutoff || (!quantile && importance[i] == cutoff))
                keep.push_back(i+1);
        }
        result[k] = wrap(keep);
    }
    return result;
}

NumericVector binary_quadratic(IntegerVector ptr, IntegerVector idx, NumericMatrix penalty) {
    if (ptr.size() < 1 || ptr[0] != 0 || penalty.nrow() != penalty.ncol())
        stop("Invalid quadratic form");
    NumericVector scores(ptr.size()-1);
    for (R_xlen_t i = 0; i < idx.size(); ++i)
        if (idx[i] < 0 || idx[i] >= penalty.nrow()) stop("Invalid binary row");
    const int rows = penalty.nrow();
    const int* offsets = ptr.begin();
    const int* indices = idx.begin();
    const double* values = penalty.begin();
    double* output = scores.begin();
    const R_xlen_t n = scores.size();
    for (R_xlen_t i = 0; i < n; ++i)
        if (offsets[i] > offsets[i+1] || offsets[i+1] > idx.size()) stop("Invalid binary offsets");
    const int threads = omp_thread_count(4);
    for (R_xlen_t first = 0; first < n; first += 8192) {
        checkUserInterrupt();
        const R_xlen_t last = std::min(n, first + 8192);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 32) num_threads(threads) if(last-first >= 512 && rows >= 100)
#endif
        for (R_xlen_t col = first; col < last; ++col) {
            const int begin = offsets[col], end = offsets[col+1];
            double score = 0;
            for (int j = begin; j < end; ++j) {
                const double* weights = values + static_cast<R_xlen_t>(indices[j]) * rows;
                double sum = 0;
                for (int k = begin; k < end; ++k) sum += weights[indices[k]];
                score -= sum;
            }
            output[col] = score;
        }
    }
    return scores;
}

NumericVector resample_columns(IntegerVector ptr, NumericVector values,
                               IntegerVector half, IntegerVector draw) {
    if (ptr.size() < 1 || ptr[0] != 0 || ptr[ptr.size()-1] != values.size())
        stop("Invalid count matrix");
    for (R_xlen_t j = 1; j < ptr.size(); ++j)
        if (ptr[j] < ptr[j-1]) stop("Invalid column offsets");
    NumericVector result = clone(values);
    for (int j : half) {
        if (j < 1 || j >= ptr.size()) stop("Invalid half-size column");
        for (int i = ptr[j-1]; i < ptr[j]; ++i) result[i] *= 0.5;
    }
    RNGScope scope;
    for (int j : draw) {
        if (j < 1 || j >= ptr.size()) stop("Invalid resampling column");
        checkUserInterrupt();
        for (int i = ptr[j-1]; i < ptr[j]; ++i) {
            double value = R::rpois(result[i]);
            if (!R_finite(value) || value > INT_MAX) stop("Artificial count outside integer range");
            result[i] = value;
        }
    }
    return result;
}

}

#include "doublet_kernels.h"
#include "motif_kernels.h"
#include "group_stats.h"
#include "deconv_kernels.h"
#include "activity_ranks.h"
#include "feather_index.h"

namespace {
NumericVector quantile_target(NumericMatrix x, NumericVector previous, double divisor) {
    const int n = x.nrow();
    if (n < 1 || previous.size() != n || !R_finite(divisor) || divisor < 1)
        stop("Invalid quantile target dimensions.");
    NumericVector target = clone(previous);
    std::vector<double> values(n);
    for (int j = 0; j < x.ncol(); ++j) {
        for (int i = 0; i < n; ++i) {
            if (!R_finite(x(i, j))) stop("Quantile normalization requires finite values.");
            values[i] = x(i, j);
        }
        std::sort(values.begin(), values.end());
        for (int i = 0; i < n; ++i) target[i] += values[i] / divisor;
    }
    return target;
}

template<class Store>
void quantile_groups(const NumericMatrix& x, Store store) {
    const int n = x.nrow();
    std::vector<int> order(n);
    for (int j = 0; j < x.ncol(); ++j) {
        if (j % 64 == 0) checkUserInterrupt();
        const double* column = x.begin() + static_cast<size_t>(j) * n;
        int left = 0, right = n;
        for (int i = 0; i < n; ++i) {
            if (!R_finite(column[i])) stop("Quantile normalization requires finite values.");
            if (column[i] == 0) order[--right] = i;
            else order[left++] = i;
        }
        std::sort(order.begin(), order.begin() + left, [column](int a, int b) {
            return column[a] < column[b];
        });
        int negative = 0;
        while (negative < left && column[order[negative]] < 0) ++negative;
        std::rotate(order.begin() + negative, order.begin() + left, order.end());
        for (int start = 0; start < n;) {
            int end = start + 1;
            while (end < n && column[order[start]] == column[order[end]]) ++end;
            const int mid = start + (end - start) / 2;
            const int rank = (end - start) % 2 ? mid : -mid;
            store(j, order, start, end, rank, column[order[start]]);
            start = end;
        }
    }
}

inline double quantile_value(const NumericVector& target, int rank) {
    return rank >= 0 ? target[rank] : 0.5 * (target[-rank - 1] + target[-rank]);
}

NumericMatrix quantile_apply(NumericMatrix x, NumericVector target) {
    if (x.nrow() < 1 || target.size() != x.nrow()) stop("Invalid quantile reference.");
    NumericMatrix result(x.nrow(), x.ncol());
    quantile_groups(x, [&](int j, const std::vector<int>& order, int start, int end, int rank, double) {
        const double value = quantile_value(target, rank);
        for (int i = start; i < end; ++i) result(order[i], j) = value;
    });
    result.attr("dimnames") = x.attr("dimnames");
    return result;
}

List quantile_cache(NumericMatrix x, NumericVector previous, double divisor) {
    if (x.nrow() < 1 || previous.size() != x.nrow() || !R_finite(divisor) || divisor < 1)
        stop("Invalid quantile target dimensions.");
    NumericVector target = clone(previous);
    int largest = 0;
    for (int j = 0; j < x.ncol(); ++j) {
        const double* first = x.begin() + static_cast<size_t>(j) * x.nrow();
        const int nonzero = x.nrow() - std::count(first, first + x.nrow(), 0.0);
        largest = std::max(largest, nonzero);
        if (2LL * largest + 2 >= x.nrow()) break;
    }
    const bool sparse = 2LL * largest + 2 < x.nrow();
    IntegerMatrix ranks(sparse ? 2 * largest + 2 : x.nrow(), x.ncol());
    if (sparse) ranks.attr("features") = x.nrow();
    quantile_groups(x, [&](int j, const std::vector<int>& order, int start, int end, int rank, double value) {
        if (sparse && value == 0) {
            ranks(0, j) = rank;
            return;
        }
        const double scaled = value / divisor;
        for (int i = start; i < end; ++i) {
            target[i] += scaled;
            if (sparse) {
                const int offset = 2 + 2 * ranks(1, j)++;
                ranks(offset, j) = order[i];
                ranks(offset + 1, j) = rank;
            } else {
                ranks(order[i], j) = rank;
            }
        }
    });
    ranks.attr("axes") = x.attr("dimnames");
    return List::create(_["target"] = target, _["ranks"] = ranks);
}

NumericMatrix quantile_decode(IntegerMatrix ranks, NumericVector target) {
    const bool sparse = ranks.hasAttribute("features");
    const int n = sparse ? as<int>(ranks.attr("features")) : ranks.nrow();
    if (n < 1 || target.size() != n || (sparse && ranks.nrow() < 2))
        stop("Invalid quantile reference.");
    NumericMatrix result(n, ranks.ncol());
    auto decode = [&](int rank) {
        if (rank <= -n || rank >= n) stop("Invalid quantile rank.");
        return quantile_value(target, rank);
    };
    if (!sparse) {
        for (R_xlen_t i = 0; i < ranks.size(); ++i) result[i] = decode(ranks[i]);
    } else {
        for (int j = 0; j < ranks.ncol(); ++j) {
            double* dest = result.begin() + static_cast<size_t>(j) * n;
            std::fill_n(dest, n, decode(ranks(0, j)));
            const int count = ranks(1, j);
            if (count < 0 || count > (ranks.nrow() - 2) / 2) stop("Invalid quantile count.");
            for (int i = 0; i < count; ++i) {
                const int row = ranks(2 + 2 * i, j);
                if (row < 0 || row >= n) stop("Invalid quantile row.");
                dest[row] = decode(ranks(3 + 2 * i, j));
            }
        }
    }
    result.attr("dimnames") = ranks.attr("axes");
    return result;
}

NumericVector genie3_fit(S4 data, IntegerVector selected, int target,
                        int rf, int mtry, int trees) {
    IntegerVector dims = data.slot("Dim"), p = data.slot("p"), i = data.slot("i");
    NumericVector x = data.slot("x");
    int samples = dims[0], n = selected.size();
    if (samples < 2 || n < 1 || target < 1 || target > dims[1] || trees < 1 ||
        mtry < 1 || static_cast<double>(samples) * n > INT_MAX ||
        p.size() != dims[1] + 1LL || i.size() != x.size())
        stop("Invalid GENIE3 input dimensions or parameters");
    using Builder = void (*)(int*, int*, float*, float*, int*, int*, int*, int*, int*, int*, int*, double*);
    auto build = reinterpret_cast<Builder>(R_FindSymbol("BuildTreeEns", "GENIE3", nullptr));
    if (!build) stop("GENIE3 tree builder is unavailable");
    std::vector<float> predictors(static_cast<size_t>(samples) * n, 0);
    std::vector<float> y(samples, 0);
    auto unpack = [&](int column, float* dest) {
        if (column < 1 || column > dims[1]) stop("Invalid GENIE3 feature");
        int c = column - 1;
        if (p[c] < 0 || p[c] > p[c+1] || p[c+1] > x.size()) stop("Invalid GENIE3 column");
        for (int k = p[c]; k < p[c+1]; ++k) {
            if (i[k] < 0 || i[k] >= samples) stop("Invalid GENIE3 row");
            dest[i[k]] = static_cast<float>(x[k]);
        }
    };
    unpack(target, y.data());
    for (int j = 0; j < n; ++j) unpack(selected[j], predictors.data() + j * samples);
    int one = 1, et = 1 - rf, bootstrap = rf, zero = 0;
    NumericVector weights(n);
    build(&samples, &n, predictors.data(), y.data(), &one, &et, &rf,
          &mtry, &trees, &bootstrap, &zero, weights.begin());
    return weights;
}

NumericMatrix smooth_product(S4 block, S4 weights) {
    IntegerVector dim = block.slot("Dim"), wd = weights.slot("Dim");
    IntegerVector p = block.slot("p"), i = block.slot("i");
    IntegerVector q = weights.slot("p"), r = weights.slot("i");
    NumericVector x = block.slot("x"), w = weights.slot("x");
    if (dim[1] != wd[0] || p.size() != dim[1]+1LL || q.size() != wd[1]+1LL ||
        i.size() != x.size() || r.size() != w.size()) stop("Invalid smoothing dimensions");
    NumericMatrix result(dim[0], wd[1]);
    for (int col = 0; col < wd[1]; ++col) {
        double* out = result.begin() + static_cast<size_t>(col) * dim[0];
        if (q[col] < 0 || q[col+1] > w.size()) stop("Invalid spatial weights");
        for (int h = q[col]; h < q[col+1]; ++h) {
            int c = r[h];
            if (c < 0 || c >= dim[1] || p[c] < 0 || p[c+1] > x.size()) stop("Invalid smoothing column");
            const double weight = w[h];
            for (int k = p[c]; k < p[c+1]; ++k) {
                if (i[k] < 0 || i[k] >= dim[0]) stop("Invalid smoothing row");
                out[i[k]] += weight * x[k];
            }
        }
    }
    return result;
}
}

namespace {
List smooth_standardize(NumericMatrix block, NumericVector means, bool scale) {
    int features = block.nrow(), spots = block.ncol();
    if (means.size() != features || spots < 1) stop("Incompatible smoothing dimensions");
    NumericMatrix out(spots, features);
    NumericVector scales(features, 1.0);
    for (int j = 0; j < spots; ++j) {
        for (int i = 0; i < features; ++i) out(j, i) = block(i, j) - means[i];
    }
    if (scale) {
        for (int i = 0; i < features; ++i) {
            long double total = 0;
            for (int j = 0; j < spots; ++j) {
                const double value = out(j, i);
                const volatile double square = value * value;
                total += square;
            }
            double sd = std::sqrt(static_cast<double>(total) / std::max(1, spots - 1));
            if (!std::isfinite(sd) || sd == 0) stop("Cannot scale smoothed feature");
            scales[i] = sd;
            for (int j = 0; j < spots; ++j) out(j, i) /= sd;
        }
    }
    return List::create(out, scales);
}
}

RCPP_MODULE(scop_native) {
    function("row_moment_blocks", &row_moment_blocks);
    function("dense_blocks", &dense_blocks);
    function("quantile_target", &quantile_target);
    function("quantile_apply", &quantile_apply);
    function("quantile_cache", &quantile_cache);
    function("quantile_decode", &quantile_decode);
    function("deconv_means", &deconv_means);
    function("deconv_distances", &deconv_distances);
    function("deconv_prediction", &deconv_prediction);
    function("smooth_standardize", &smooth_standardize);
    function("genie3_fit", &genie3_fit);
    function("smooth_product", &smooth_product);
    function("feather_index", &feather_index);
    function("join_sparse_rows", &join_sparse_rows);
    function("grouped_sparse_stats", &grouped_sparse_stats);
    function("dem_statistics", &dem_statistics);
    function("recovery_moments", &recovery_moments);
    function("grouped_medians", &grouped_medians);
    function("activity_permutation", &activity_permutation);
    function("sparse_activity_ranks", &sparse_activity_ranks);
    function("ordered_group_rows", &ordered_group_rows);
    function("distinct_points", &distinct_points);
    function("peak_partition", &peak_partition);
    function("peak_tfidf", &peak_tfidf);
    function("normalized_count_stats", &normalized_count_stats);
    function("aggregate_count_rows", &aggregate_count_rows);
    function("interval_pairs", &interval_pairs);
    function("resample", &resample_columns);
    function("grouped_links", &grouped_links);
    function("quadratic", &binary_quadratic);
    function("neighbors", &neighbor_summary);
    function("discordance", &binary_discordance);
}
