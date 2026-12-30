#pragma once

namespace {
NumericMatrix dem_statistics(SEXP input, int foreground, IntegerVector rows) {
    const bool sparse = Rf_isS4(input);
    NumericMatrix dense;
    IntegerVector ptr, idx;
    NumericVector data;
    int m, height;
    if (sparse) {
        S4 x(input);
        IntegerVector dim = x.slot("Dim");
        height = dim[0];
        m = dim[1];
        ptr = x.slot("p");
        idx = x.slot("i");
        data = x.slot("x");
        if (ptr.size() != m + 1LL || ptr[0] || ptr[m] != idx.size() || idx.size() != data.size())
            stop("Invalid score matrix.");
        for (int j = 0; j < m; ++j) if (ptr[j] > ptr[j+1]) stop("Invalid motif offsets.");
    } else {
        dense = as<NumericMatrix>(input);
        height = dense.nrow();
        m = dense.ncol();
    }
    int n = rows.size(), background = n - foreground;
    std::vector<int> lookup(height,-1);
    for (int i = 0; i < n; ++i) {
        int r = rows[i];
        if (r < 1 || r > height) stop("Invalid region index.");
        lookup[r-1] = i;
    }
    if (foreground < 1 || foreground >= n) stop("Invalid DEM contrast.");
    NumericMatrix out(3,m);
    const double* scores = sparse ? data.begin() : dense.begin();
    const int* p = ptr.begin();
    const int* indices = idx.begin();
    const int* selected = rows.begin();
    double* results = out.begin();

    int threads = omp_thread_count(m);
    std::vector<std::exception_ptr> errors(m);
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) if(m > 8)
#endif
    for (int j = 0; j < m; ++j) {
        try {
            std::vector<std::pair<double,bool>> values;
            values.reserve(n);
            std::vector<double> ordered(n);
            if (sparse) {
                for (int t = p[j]; t < p[j+1]; ++t) {
                    int r = indices[t];
                    if (r < 0 || r >= height) throw std::runtime_error("Invalid motif row.");
                    int pos = lookup[r];
                    if (pos >= 0) ordered[pos] = scores[t];
                }
            } else {
                for (int i = 0; i < n; ++i) ordered[i] = scores[size_t(height)*j+selected[i]-1];
            }
            int zeros = 0, foregroundZeros = 0;
            double fg = 0, bg = 0;
            for (int i = 0; i < n; ++i) {
                double v = ordered[i];
                if (!std::isfinite(v)) throw std::runtime_error("Non-finite motif score.");
                if (v == 0) {
                    ++zeros;
                    foregroundZeros += i < foreground;
                    continue;
                }
                if (i < foreground) fg += v; else bg += v;
                values.emplace_back(v, i < foreground);
            }
            std::sort(values.begin(), values.end(), [](const auto& a, const auto& b) {
                return a.first < b.first;
            });
            double rank = 0;
            int offset = 0;
            const int nonzero = n - zeros;
            for (int a = 0, b; a < nonzero; a = b) {
                if (!offset && zeros && values[a].first > 0) {
                    rank += foregroundZeros * (a + (zeros + 1.0) * 0.5);
                    offset = zeros;
                }
                b = a;
                int count = 0;
                while (b < nonzero && values[b].first == values[a].first) count += values[b++].second;
                rank += count * ((double(a) + b + 1) * 0.5 + offset);
            }
            if (!offset) rank += foregroundZeros * (nonzero + (zeros + 1.0) * 0.5);
            double prod = double(foreground) * background;
            double* result = results + 3LL*j;
            result[0] = fg / foreground;
            result[1] = bg / background;
            result[2] = (rank - foreground * (n + 1.0) / 2) / std::sqrt(prod * (n + 1.0) / 12);
        } catch (...) { errors[j] = std::current_exception(); }
    }
    for (auto error : errors) if (error) std::rethrow_exception(error);
    return out;
}

List recovery_moments(NumericMatrix x, int total, int limit, int cutoff) {
    if (limit < 1 || limit > total || cutoff < 1 || cutoff > limit || !x.nrow())
        stop("Invalid recovery limits.");
    NumericMatrix delta(limit,2);
    NumericVector auc(x.ncol());
    std::vector<int> ranks;
    for (int j = 0; j < x.ncol(); ++j) {
        ranks.clear();
        for (int i = 0; i < x.nrow(); ++i) {
            double r = x(i,j);
            if (!R_finite(r) || r < 0 || r >= total || r != std::floor(r))
                stop("Expected zero-based motif ranks within the database.");
            if (r < limit) ranks.push_back(int(r));
        }
        std::sort(ranks.begin(), ranks.end());
        double area = 0, count = 0;
        for (int r : ranks) {
            delta(r,0) += 1;
            delta(r,1) += 2 * count++ + 1;
            area += std::max(0, cutoff - 1 - r);
        }
        auc[j] = area / (double(cutoff) * x.nrow());
    }
    return List::create(_["delta"] = delta, _["auc"] = auc);
}
}
