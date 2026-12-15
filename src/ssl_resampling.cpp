#include <Rcpp.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <vector>

// sample.int(n, k) without replacement, as do_sample of R
static std::vector<int> ssl_sample_int(int n, int k) {
    std::vector<int> x(n), y(k);
    for (int i = 0; i < n; i++)
        x[i] = i;
    for (int i = 0; i < k; i++) {
        int j = (int) R_unif_index((double) n);
        y[i] = x[j] + 1;
        x[j] = x[--n];
    }
    return y;
}

// sample(v, k): a single number v >= 1 draws from 1:v, as R does
static std::vector<int> ssl_sample_vec(const std::vector<int>& v, int k) {
    if (v.size() == 1 && v[0] >= 1)
        return ssl_sample_int(v[0], k);
    std::vector<int> s = ssl_sample_int((int) v.size(), k), out(k);
    for (int i = 0; i < k; i++)
        out[i] = v[s[i] - 1];
    return out;
}

static bool ssl_has(const std::vector<int>& v, int p) {
    return std::find(v.begin(), v.end(), p) != v.end();
}

// Two quarter-balanced index sets per row, with the draws of sits 2.0.0
// [[Rcpp::export]]
Rcpp::List C_ssl_resampling_draws(int n_rows, int n_times) {
    Rcpp::RNGScope scope;
    int t_up = 2 * n_times;
    int t_sub = n_times / 2;
    int pq = t_sub / 4;
    int qs = t_up / 4;
    Rcpp::IntegerMatrix m1(n_rows, t_sub), m2(n_rows, t_sub);
    for (int r = 0; r < n_rows; r++) {
        std::vector<int> idx1, idx2;
        for (int j = 0; j < 4; j++) {
            int start = j * qs + 1;
            int end = std::min((j + 1) * qs, t_up);
            std::vector<int> q;
            for (int p = start; p <= end; p++)
                q.push_back(p);
            std::vector<int> sel1 = ssl_sample_vec(q, pq);
            std::sort(sel1.begin(), sel1.end());
            std::vector<int> remain;
            for (int p : q)
                if (!ssl_has(sel1, p))
                    remain.push_back(p);
            std::vector<int> sel2 = ssl_sample_vec(remain, pq);
            std::sort(sel2.begin(), sel2.end());
            idx1.insert(idx1.end(), sel1.begin(), sel1.end());
            idx2.insert(idx2.end(), sel2.begin(), sel2.end());
        }
        std::vector<int> leftover;
        for (int p = 1; p <= t_up; p++)
            if (!ssl_has(idx1, p) && !ssl_has(idx2, p))
                leftover.push_back(p);
        int need1 = t_sub - (int) idx1.size();
        int need2 = t_sub - (int) idx2.size();
        if (need1 + need2 > 0 && leftover.size() > 0) {
            int k = std::min(need1 + need2, (int) leftover.size());
            std::vector<int> extra = ssl_sample_vec(leftover, k);
            if (need1 > 0) {
                int n_take = std::min(need1, (int) extra.size());
                idx1.insert(idx1.end(), extra.begin(),
                            extra.begin() + n_take);
                std::sort(idx1.begin(), idx1.end());
                extra.erase(extra.begin(), extra.begin() + n_take);
            }
            if (need2 > 0 && extra.size() > 0) {
                int n_take = std::min(need2, (int) extra.size());
                idx2.insert(idx2.end(), extra.begin(),
                            extra.begin() + n_take);
                std::sort(idx2.begin(), idx2.end());
            }
        }
        for (int c = 0; c < t_sub; c++) {
            m1(r, c) = idx1[c];
            m2(r, c) = idx2[c];
        }
    }
    return Rcpp::List::create(Rcpp::Named("idx1") = m1,
                              Rcpp::Named("idx2") = m2);
}
