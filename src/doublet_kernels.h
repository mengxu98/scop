#pragma once
#include <unordered_set>
#include <numeric>
#include <cstdint>

namespace {
struct PeakPartition {
    const double* points;
    int n, d, k;
    std::vector<double> means, gain, loss, cached, wss;
    std::vector<int> labels, second, size;
    std::vector<int64_t> changed, live;
    std::vector<char> recent;
    int idle = 0;

    PeakPartition(const double* x, int rows, int dims, int groups) :
        points(x), n(rows), d(dims), k(groups), means(size_t(k)*d), gain(k), loss(k),
        cached(n), wss(k), labels(n), second(n), size(k), changed(k,-1), live(k), recent(k,1) {}

    double dist(int i, int c, double limit = R_PosInf) const {
        const double* a = points + size_t(i)*d;
        const double* b = means.data() + size_t(c)*d;
        double sum = 0;
        for (int j = 0; j < d; ++j) {
            double delta = a[j] - b[j];
            sum += delta * delta;
            if (sum >= limit) break;
        }
        return sum;
    }

    void update(int c) {
        const double m = size[c];
        gain[c] = m / (m + 1);
        loss[c] = m <= 1 ? 1e30 : m / (m - 1);
    }

    void transfer(int i, int from, int to) {
        double* a = means.data() + size_t(from)*d;
        double* b = means.data() + size_t(to)*d;
        const double* point = points + size_t(i)*d;
        for (int j = 0; j < d; ++j) {
            a[j] = (a[j]*size[from] - point[j]) / (size[from]-1);
            b[j] = (b[j]*size[to] + point[j]) / (size[to]+1);
        }
        --size[from];
        ++size[to];
        update(from);
        update(to);
        second[i] = from;
        labels[i] = to;
        idle = 0;
    }

    bool optimal() {
        for (int c = 0; c < k; ++c) if (recent[c]) live[c] = int64_t(n)+1;
        for (int i = 0; i < n; ++i) {
            ++idle;
            int a = labels[i], b = second[i];
            if (size[a] > 1) {
                if (changed[a]) cached[i] = dist(i,a)*loss[a];
                double best = dist(i,b)*gain[b];
                for (int c = 0; c < k; ++c) {
                    if (c == a || c == second[i] || (live[a] <= i+1 && live[c] <= i+1)) continue;
                    double bound = best/gain[c], value = dist(i,c,bound);
                    if (value < bound) {
                        b = c;
                        best = value*gain[c];
                    }
                }
                if (best < cached[i]) {
                    changed[a] = changed[b] = i+1;
                    live[a] = live[b] = int64_t(n)+i+1;
                    transfer(i,a,b);
                } else second[i] = b;
            }
            if (idle == n) return true;
        }
        for (int c = 0; c < k; ++c) {
            recent[c] = 0;
            live[c] -= n;
        }
        return false;
    }

    bool quick() {
        int stable = 0;
        int64_t step = 0;
        const int64_t limit = std::min<int64_t>(INT_MAX, int64_t(n)*50);
        while (stable < n) {
            for (int i = 0; i < n && stable < n; ++i) {
                if (++step >= limit) return false;
                ++stable;
                int a = labels[i], b = second[i];
                if (size[a] == 1) continue;
                if (step <= changed[a]) cached[i] = dist(i,a)*loss[a];
                if (step >= changed[a] && step >= changed[b]) continue;
                double bound = cached[i]/gain[b];
                if (dist(i,b,bound) < bound) {
                    stable = 0;
                    changed[a] = changed[b] = step + n;
                    recent[a] = recent[b] = 1;
                    transfer(i,a,b);
                }
            }
        }
        return true;
    }

    void recenter() {
        std::fill(means.begin(), means.end(), 0);
        for (int i = 0; i < n; ++i) {
            double* center = means.data()+size_t(labels[i])*d;
            for (int j = 0; j < d; ++j) center[j] += points[size_t(i)*d+j];
        }
        for (int c = 0; c < k; ++c)
            for (int j = 0; j < d; ++j) means[size_t(c)*d+j] /= size[c];
    }

    bool fit(const int* init) {
        for (int c = 0; c < k; ++c)
            std::copy_n(points+size_t(init[c]-1)*d, d, means.data()+size_t(c)*d);
        for (int i = 0; i < n; ++i) {
            double best = R_PosInf, next = R_PosInf;
            for (int c = 0; c < k; ++c) {
                double v = dist(i,c,next);
                if (v >= next) continue;
                if (v < best) {
                    second[i] = labels[i];
                    next = best;
                    labels[i] = c;
                    best = v;
                } else {
                    second[i] = c;
                    next = v;
                }
            }
            ++size[labels[i]];
        }
        for (int c = 0; c < k; ++c) {
            if (!size[c]) return false;
            update(c);
        }
        recenter();
        for (int round = 0; round < 100; ++round) {
            if (optimal()) break;
            if (!quick()) return false;
            if (k == 2) break;
            if (round == 99) return false;
            std::fill(changed.begin(), changed.end(), 0);
        }
        recenter();
        for (int j = 0; j < d; ++j) {
            for (int i = 0; i < n; ++i) {
                int c = labels[i];
                double delta = points[size_t(i)*d+j] - means[size_t(c)*d+j];
                wss[c] += delta*delta;
            }
        }
        return true;
    }
};

IntegerVector distinct_points(NumericMatrix x) {
    const int d = x.nrow();
    const double* data = x.begin();
    auto hash = [=](int i) {
        size_t value = 0;
        for (int j = 0; j < d; ++j)
            value ^= std::hash<double>{}(data[size_t(i)*d+j]) + 0x9e3779b9 + (value<<6) + (value>>2);
        return value;
    };
    auto equal = [=](int i, int j) {
        return std::equal(data+size_t(i)*d, data+size_t(i+1)*d, data+size_t(j)*d);
    };
    std::unordered_set<int, decltype(hash), decltype(equal)> seen(0,hash,equal);
    std::vector<int> first;
    for (int i = 0; i < x.ncol(); ++i)
        if (seen.insert(i).second) first.push_back(i+1);
    return wrap(first);
}

IntegerVector peak_partition(NumericMatrix points, IntegerMatrix starts) {
    int n = points.ncol(), d = points.nrow(), k = starts.nrow(), trials = starts.ncol();
    if (k < 2 || k >= n || !d || trials != 3) stop("Invalid cluster dimensions.");
    for (int i : starts) if (i < 1 || i > n) stop("Invalid cluster seed.");
    for (double v : points) if (!R_finite(v)) stop("Invalid feature embedding.");
    const double* x = points.begin();
    const int* seeds = starts.begin();
    std::vector<std::vector<int>> groups(trials);
    std::vector<double> costs(trials, R_PosInf);
    std::vector<std::exception_ptr> failures(trials);
    int threads = omp_thread_count(trials);
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) if(n >= 10000)
#endif
    for (int t = 0; t < trials; ++t) {
        try {
            PeakPartition model(x,n,d,k);
            if (model.fit(seeds+size_t(t)*k)) {
                groups[t].swap(model.labels);
                costs[t] = std::accumulate(model.wss.begin(), model.wss.end(), 0.0L);
            }
        } catch (...) { failures[t] = std::current_exception(); }
    }
    for (auto e : failures) if (e) std::rethrow_exception(e);
    for (double v : costs) if (!R_finite(v)) return IntegerVector();
    const auto& best = groups[std::min_element(costs.begin(),costs.end())-costs.begin()];
    IntegerVector out(n);
    for (int i = 0; i < n; ++i) out[i] = best[i]+1;
    return out;
}
}

namespace {
template<class Visitor>
void visit_count_columns(Function read, int rows, int cols, Visitor visit, bool signed_values = false) {
    if (rows <= 0 || cols <= 0) stop("Expected nonempty counts.");
    const int width = std::max(1, std::min(256, 64000000 / rows));
    for (int first = 0; first < cols;) {
        checkUserInterrupt();
        int end = first + std::min(width, cols-first);
        S4 block = read(first+1,end);
        IntegerVector dim = block.slot("Dim"), ptr = block.slot("p"), idx = block.slot("i");
        NumericVector values = block.slot("x");
        if (dim.size()!=2 || dim[0]!=rows || dim[1]!=end-first ||
            ptr.size()!=end-first+1 || ptr[0]!=0 || idx.size()!=values.size() ||
            ptr[end-first]!=values.size()) stop("Invalid sparse block.");
        for (int j = 0; j < end-first; ++j) {
            if (ptr[j+1]<ptr[j] || ptr[j+1]>idx.size()) stop("Invalid sparse offsets.");
            for (int t = ptr[j]; t < ptr[j+1]; ++t)
                if (idx[t]<0 || idx[t]>=rows || (!signed_values && values[t]<0) || !R_finite(values[t]))
                    stop("Invalid sparse counts.");
            visit(first+j, ptr[j], ptr[j+1], idx.begin(), values.begin());
        }
        first = end;
    }
}

List peak_tfidf(Function read, NumericVector sums, int cols, int capacity) {
    if (capacity < 0 || cols < 1 || cols == INT_MAX) stop("Invalid fit dimensions.");
    IntegerVector ptr(cols+1), idx(capacity);
    NumericVector data(capacity);
    int used = 0;
    for (double s : sums) if (!R_finite(s) || s < 1) stop("Invalid peak sum.");
    visit_count_columns(read,sums.size(),cols,[&](int col,int start,int end,const int* ii,const double* xx){
        double total = std::accumulate(xx+start,xx+end,0.0);
        double scale = total > 0 ? 1.0/total : 0;
        for (int t = start; t < end; ++t) {
            if (!xx[t]) continue;
            if (used >= capacity) stop("Peak totals changed while fitting.");
            int i = ii[t];
            idx[used] = i;
            data[used++] = std::log1p(10000.0*((cols/sums[i])*(xx[t]*scale)));
        }
        ptr[col+1] = used;
    });
    if (used != capacity) stop("Unexpected nonzero count.");
    return List::create(_["p"]=ptr, _["i"]=idx, _["x"]=data);
}

NumericMatrix aggregate_count_rows(Function read, IntegerVector group, int cols, int k) {
    if (k < 1 || cols < 1) stop("Invalid aggregate dimensions.");
    for (int g : group) if (g < 0 || g > k) stop("Invalid feature group.");
    NumericMatrix result(k,cols);
    visit_count_columns(read,group.size(),cols,[&](int col,int start,int end,const int* ii,const double* xx){
        double* dest = result.begin()+size_t(col)*k;
        for (int t = start; t < end; ++t) {
            int g = group[ii[t]];
            if (g) dest[g-1] += xx[t];
        }
    });
    return result;
}
}
namespace {
List normalized_count_stats(Function read, LogicalVector keep, int cols) {
    int count = 0;
    for (int v : keep) {
        if (v == NA_LOGICAL) stop("Missing feature selection.");
        count += v;
    }
    if (!count || cols < 2) stop("Insufficient counts for feature selection.");
    NumericVector scale(cols), variance(keep.size(), NA_REAL);
    std::vector<long double> sums(keep.size()), squares(keep.size());
    visit_count_columns(read,keep.size(),cols,[&](int col,int start,int end,const int* ii,const double* xx){
        double total = 0;
        for (int t = start; t < end; ++t) if (keep[ii[t]]) total += std::log1p(xx[t]);
        scale[col] = total/count;
        if (!total) return;
        for (int t = start; t < end; ++t) {
            int row = ii[t];
            if (!keep[row]) continue;
            long double y = std::log1p(xx[t])/scale[col];
            sums[row] += y;
            squares[row] += y*y;
        }
    });
    for (R_xlen_t i = 0; i < keep.size(); ++i) if (keep[i]) {
        variance[i] = std::max(0.0L, squares[i]-sums[i]*sums[i]/cols)/(cols-1);
    }
    return List::create(_["mean"]=scale, _["variance"]=variance);
}
}
