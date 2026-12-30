#pragma once

#include <numeric>
#include <R_ext/Random.h>

namespace {
std::vector<int> activity_target_index(int n, IntegerVector targets) {
    if (targets.size() > n) stop("Invalid activity target count.");
    std::vector<int> position(n, -1);
    for (int i = 0; i < targets.size(); ++i) {
        if (targets[i] < 1 || targets[i] > n || position[targets[i] - 1] != -1)
            stop("Invalid activity target index.");
        position[targets[i] - 1] = i;
    }
    return position;
}

NumericMatrix activity_permutation(NumericMatrix block, IntegerVector targets, int skip) {
    RNGScope rng;
    const int n = block.nrow(), m = block.ncol();
    if (n <= 0 || skip < 0 || targets.size() > n) stop("Invalid activity permutation.");
    const auto position = activity_target_index(n, targets);
    std::vector<int> pool(n);
    NumericMatrix out(targets.size(), m);
    for (int j = 0; j < m; ++j) {
        if (j % 32 == 0) checkUserInterrupt();
        std::iota(pool.begin(), pool.end(), 0);
        for (int i = 0; i < n; ++i) {
            const int draw = static_cast<int>(R_unif_index(n - i));
            if (position[i] >= 0) out(position[i], j) = block(pool[draw], j);
            pool[draw] = pool[n - i - 1];
        }
    }
    for (int j = 0; j < skip; ++j) {
        if (j % 32 == 0) checkUserInterrupt();
        for (int left = n; left > 0; --left) R_unif_index(left);
    }
    return out;
}

List sparse_activity_ranks(S4 x, IntegerVector rows) {
    IntegerVector dim = x.slot("Dim"), ptr = x.slot("p"), index = x.slot("i");
    NumericVector value = x.slot("x");
    const int n = dim[0], m = dim[1];
    if (n <= 0 || m <= 0 || ptr.size() != static_cast<R_xlen_t>(m) + 1 ||
        ptr[0] != 0 || ptr[m] != value.size() || value.size() != index.size())
        stop("Invalid sparse activity input.");
    const auto lookup = activity_target_index(n, rows);
    NumericMatrix ranks(rows.size(), m);
    NumericVector extent(m);
    std::vector<std::pair<double, int>> entries;
    for (int j = 0; j < m; ++j) {
        checkUserInterrupt();
        entries.clear();
        if (ptr[j] > ptr[j + 1] || ptr[j + 1] > value.size()) stop("Invalid column offsets.");
        int neg = 0;
        for (int k = ptr[j]; k < ptr[j + 1]; ++k) {
            if (index[k] < 0 || index[k] >= n || !R_finite(value[k]) ||
                (k > ptr[j] && index[k] <= index[k - 1]))
                stop("Expected finite expression and valid row indices.");
            if (value[k] == 0) continue;
            entries.emplace_back(value[k], lookup[index[k]]);
            neg += value[k] < 0;
        }
        std::sort(entries.begin(), entries.end());
        const int count = entries.size(), zeros = n - count;
        const double zero = (neg + (zeros + 1.0) / 2) / (n + 1.0);
        auto out = ranks.begin() + j * rows.size();
        std::fill(out, out + rows.size(), zero);
        double bound = zeros ? std::abs(zero - .5) : 0;
        for (int k = 0; k < count;) {
            int end = k + 1;
            while (end < count && entries[k].first == entries[end].first) ++end;
            double p = ((k + 1.0 + end) / 2 + (k >= neg ? zeros : 0)) / (n + 1.0);
            bound = std::max(bound, std::abs(p - .5));
            for (; k < end; ++k)
                if (entries[k].second >= 0) out[entries[k].second] = p;
        }
        extent[j] = 2 * bound;
    }
    return List::create(_["ranks"] = ranks, _["extent"] = extent);
}
}
