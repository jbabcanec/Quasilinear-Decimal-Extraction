// reldfs.cpp -- exhaustive few-term relation search (closure DFS), C++ port of relsearch.py's core.
//
// input (stdin):
//   n cap maxsize
//   n lines: w r k p1 e1 ... pk ek      (sorted by w ascending; primes are small integer ids)
// output (stdout): one line per closed subset of full rank deficiency >= 1:
//   S i1 i2 ... im
// Python then computes the exact integer kernel and the angle.
//
// Closure condition: every prime occurring in the subset occurs in >= 2 members.
// Canonical start: the member of smallest index; only larger indices are added.
#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <unordered_set>

using namespace std;
typedef long long ll;
typedef unsigned long long ull;

static int n, maxsize;
static double cap;
static vector<double> w;
static vector<int> rr;
static vector<vector<pair<int,int>>> vec;    // (prime, exp)
static vector<vector<int>> byp;              // prime -> sorted candidate indices
static unordered_set<ull> visited;
static ll nout = 0, nvisit = 0;
static const ull MODP = 2305843009213693951ULL; // 2^61-1

static ull mulmod(ull a, ull b) { return (ull)((__uint128_t)a * b % MODP); }
static ull powmod(ull a, ull e) { ull r = 1; while (e) { if (e & 1) r = mulmod(r, a); a = mulmod(a, a); e >>= 1; } return r; }

static int rank_mod(const vector<int>& sub, const vector<int>& primes) {
    int R = primes.size(), C = sub.size();
    vector<vector<ull>> M(R, vector<ull>(C, 0));
    for (int c = 0; c < C; c++)
        for (auto& pe : vec[sub[c]]) {
            int r = lower_bound(primes.begin(), primes.end(), pe.first) - primes.begin();
            ll e = pe.second;
            M[r][c] = e >= 0 ? (ull)e : MODP - (ull)(-e);
        }
    int rank = 0;
    for (int c = 0; c < C && rank < R; c++) {
        int piv = -1;
        for (int r = rank; r < R; r++) if (M[r][c]) { piv = r; break; }
        if (piv < 0) continue;
        swap(M[piv], M[rank]);
        ull inv = powmod(M[rank][c], MODP - 2);
        for (int r = 0; r < R; r++) if (r != rank && M[r][c]) {
            ull f = mulmod(M[r][c], inv);
            for (int k = c; k < C; k++) M[r][k] = (M[r][k] + MODP - mulmod(f, M[rank][k])) % MODP;
        }
        rank++;
    }
    return rank;
}

static ull hsub(vector<int> s) {
    sort(s.begin(), s.end());
    ull h = 1469598103934665603ULL;
    for (int x : s) { h ^= (ull)x + 0x9e3779b97f4a7c15ULL; h *= 1099511628211ULL; h ^= h >> 29; }
    return h;
}

static void dfs(vector<int>& sub, double cost, int start) {
    ull h = hsub(sub);
    if (visited.size() > 4000000) visited.clear();   // memory bound; only costs re-exploration
    if (!visited.insert(h).second) return;
    nvisit++;
    // prime counts
    vector<pair<int,int>> cnt;   // (prime, count)
    for (int i : sub) for (auto& pe : vec[i]) {
        bool f = false;
        for (auto& c : cnt) if (c.first == pe.first) { c.second++; f = true; break; }
        if (!f) cnt.push_back({pe.first, 1});
    }
    vector<int> open;
    for (auto& c : cnt) if (c.second == 1) open.push_back(c.first);
    if (open.empty()) {
        vector<int> primes;
        for (auto& c : cnt) primes.push_back(c.first);
        sort(primes.begin(), primes.end());
        int rk = rank_mod(sub, primes);
        if (rk < (int)sub.size()) {
            printf("S");
            for (int i : sub) printf(" %d", i);
            printf("\n");
            nout++;
        }
        if ((int)sub.size() >= maxsize) return;
        vector<int> nb;
        for (auto& c : cnt) {
            auto& L = byp[c.first];
            for (auto it = upper_bound(L.begin(), L.end(), start); it != L.end(); ++it) {
                int j = *it;
                if (cost + w[j] > cap) break;
                nb.push_back(j);
            }
        }
        sort(nb.begin(), nb.end());
        nb.erase(unique(nb.begin(), nb.end()), nb.end());
        for (int j : nb) {
            if (find(sub.begin(), sub.end(), j) != sub.end()) continue;
            sub.push_back(j);
            dfs(sub, cost + w[j], start);
            sub.pop_back();
        }
        return;
    }
    if ((int)sub.size() >= maxsize) return;
    double lb = 0;
    int bestp = -1; long bestn = -1;
    for (int p : open) {
        auto& L = byp[p];
        auto it = upper_bound(L.begin(), L.end(), start);
        double m = -1;
        long cntj = 0;
        for (auto jt = it; jt != L.end(); ++jt) {
            if (find(sub.begin(), sub.end(), *jt) != sub.end()) continue;
            if (m < 0) m = w[*jt];
            if (cost + w[*jt] > cap) break;
            cntj++;
        }
        if (m < 0 || cntj == 0) return;
        if (m > lb) lb = m;
        if (bestn < 0 || cntj < bestn) { bestn = cntj; bestp = p; }
    }
    if (cost + lb > cap) return;
    bool last = ((int)sub.size() + 1 == maxsize);
    auto& L = byp[bestp];
    for (auto it = upper_bound(L.begin(), L.end(), start); it != L.end(); ++it) {
        int j = *it;
        if (cost + w[j] > cap) break;
        if (find(sub.begin(), sub.end(), j) != sub.end()) continue;
        if (last) {   // j must contain every open prime
            bool ok = true;
            for (int p : open) {
                bool f = false;
                for (auto& pe : vec[j]) if (pe.first == p) { f = true; break; }
                if (!f) { ok = false; break; }
            }
            if (!ok) continue;
        }
        sub.push_back(j);
        dfs(sub, cost + w[j], start);
        sub.pop_back();
    }
}

int main() {
    if (scanf("%d %lf %d", &n, &cap, &maxsize) != 3) return 1;
    w.resize(n); rr.resize(n); vec.resize(n);
    int maxp = 0;
    for (int i = 0; i < n; i++) {
        int k;
        if (scanf("%lf %d %d", &w[i], &rr[i], &k) != 3) return 1;
        for (int t = 0; t < k; t++) { int p, e; if (scanf("%d %d", &p, &e) != 2) return 1; vec[i].push_back({p, e}); maxp = max(maxp, p); }
    }
    byp.assign(maxp + 1, {});
    for (int i = 0; i < n; i++) for (auto& pe : vec[i]) byp[pe.first].push_back(i);
    for (int s = 0; s < n; s++) {
        if (w[s] > cap) break;
        vector<int> sub = {s};
        visited.clear();
        dfs(sub, w[s], s);
    }
    fprintf(stderr, "visited %lld states, %lld closed rank-deficient subsets\n", nvisit, nout);
    return 0;
}
