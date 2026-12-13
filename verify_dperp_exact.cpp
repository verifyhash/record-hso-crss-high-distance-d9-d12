// Standalone exact parity-check dual-distance verifier for GF(4)-linear
// Hermitian self-orthogonal codes in codes/*.txt.
// Verifies:
//   1. Exact row rank_F4(G) = m and Hermitian self-orthogonality G * G^dagger = 0.
//   2. Direct verification that the blockwise cyclic shift isometry sigma preserves C.
//   3. Exact nonexistence of any nonzero vector in C^{perp_H} = ker(G^{(2)})
//      of Hamming weight < d_dual using symmetry-reduced meet-in-the-middle.
//   4. Must-fail mutation control rejecting a single-entry perturbation of G.
//
// Compile: g++ -O3 -fopenmp -std=c++20 verify_dperp_exact.cpp -o verify_dperp_exact
// Run:     ./verify_dperp_exact <matrix_file> <m0> <l> <border_cols> <d_dual> [threads]

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

static constexpr uint8_t MUL4[4][4] = {
    {0, 0, 0, 0},
    {0, 1, 2, 3},
    {0, 2, 3, 1},
    {0, 3, 1, 2},
};
static constexpr uint8_t CONJ4[4] = {0, 1, 3, 2};
static constexpr uint8_t INV4[4]  = {0, 1, 3, 2};
static constexpr int MAX_N = 132;

struct CompactHash64 {
    uint64_t mask;
    uint32_t epoch;
    std::vector<uint64_t> keys;
    std::vector<uint32_t> epochs;
    std::vector<uint8_t>  vals;

    explicit CompactHash64(uint64_t pow2_size)
        : mask(pow2_size - 1), epoch(1),
          keys(pow2_size, 0), epochs(pow2_size, 0), vals(pow2_size, 0) {}

    inline void clear() {
        ++epoch;
        if (epoch == 0) {
            std::fill(epochs.begin(), epochs.end(), 0);
            epoch = 1;
        }
    }

    static inline uint64_t hash64(uint64_t x) {
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebULL;
        x ^= x >> 31;
        return x;
    }

    inline bool insert_unique(uint64_t k) {
        uint64_t h = hash64(k) & mask;
        while (epochs[h] == epoch) {
            if (keys[h] == k) return true;
            h = (h + 1) & mask;
        }
        epochs[h] = epoch;
        keys[h] = k;
        return false;
    }

    inline bool contains(uint64_t k) const {
        uint64_t h = hash64(k) & mask;
        while (epochs[h] == epoch) {
            if (keys[h] == k) return true;
            h = (h + 1) & mask;
        }
        return false;
    }

    inline void insert_min(uint64_t k, uint8_t v) {
        uint64_t h = hash64(k) & mask;
        while (epochs[h] == epoch) {
            if (keys[h] == k) { if (v < vals[h]) vals[h] = v; return; }
            h = (h + 1) & mask;
        }
        epochs[h] = epoch; keys[h] = k; vals[h] = v;
    }

    inline uint8_t get_min(uint64_t k) const {
        uint64_t h = hash64(k) & mask;
        while (epochs[h] == epoch) {
            if (keys[h] == k) return vals[h];
            h = (h + 1) & mask;
        }
        return 255;
    }

    inline void insert_max(uint64_t k, uint8_t v) {
        uint64_t h = hash64(k) & mask;
        while (epochs[h] == epoch) {
            if (keys[h] == k) { if (v > vals[h]) vals[h] = v; return; }
            h = (h + 1) & mask;
        }
        epochs[h] = epoch; keys[h] = k; vals[h] = v;
    }

    inline uint8_t get_max(uint64_t k) const {
        uint64_t h = hash64(k) & mask;
        while (epochs[h] == epoch) {
            if (keys[h] == k) return vals[h];
            h = (h + 1) & mask;
        }
        return 0;
    }
};

static std::vector<std::vector<uint8_t>> load_matrix(const std::string& path) {
    std::ifstream in(path);
    std::vector<std::vector<uint8_t>> G;
    std::string line;
    while (std::getline(in, line)) {
        size_t pos = line.find_first_not_of(" \t\r\n");
        if (pos == std::string::npos || line[pos] == '#') continue;
        std::istringstream iss(line);
        std::vector<uint8_t> row;
        int tok;
        while (iss >> tok) row.push_back((uint8_t)tok);
        if (!row.empty()) G.push_back(std::move(row));
    }
    return G;
}

static bool check_hso(const std::vector<std::vector<uint8_t>>& G) {
    int m = (int)G.size(), n = (int)G[0].size();
    for (int i = 0; i < m; ++i)
        for (int j = i; j < m; ++j) {
            uint8_t acc = 0;
            for (int c = 0; c < n; ++c) acc ^= MUL4[G[i][c]][CONJ4[G[j][c]]];
            if (acc != 0) return false;
        }
    return true;
}

static int rank_gf4(std::vector<std::vector<uint8_t>> M) {
    int m = (int)M.size(), n = (int)M[0].size(), row = 0;
    for (int col = 0; col < n && row < m; ++col) {
        int piv = -1;
        for (int r = row; r < m; ++r) if (M[r][col]) { piv = r; break; }
        if (piv < 0) continue;
        std::swap(M[row], M[piv]);
        uint8_t invp = INV4[M[row][col]];
        for (int c = col; c < n; ++c) M[row][c] = MUL4[M[row][c]][invp];
        for (int r = 0; r < m; ++r) {
            if (r == row || !M[r][col]) continue;
            uint8_t f = M[r][col];
            for (int c = col; c < n; ++c) M[r][c] ^= MUL4[f][M[row][c]];
        }
        ++row;
    }
    return row;
}

static bool verify_shift_automorphism(const std::vector<std::vector<uint8_t>>& G, int m0, int l) {
    int m = (int)G.size(), n = (int)G[0].size();
    for (int r = 0; r < m; ++r) {
        std::vector<uint8_t> sr(n, 0);
        for (int b = 0; b < l; ++b) {
            int base = b * m0;
            sr[base] = G[r][base + m0 - 1];
            for (int j = 1; j < m0; ++j) sr[base + j] = G[r][base + j - 1];
        }
        for (int j = l * m0; j < n; ++j) sr[j] = G[r][j];
        bool ok = false;
        for (int r2 = 0; r2 < m && !ok; ++r2) {
            for (int sc = 1; sc <= 3; ++sc) {
                bool eq = true;
                for (int c = 0; c < n; ++c) if (sr[c] != MUL4[sc][G[r2][c]]) { eq = false; break; }
                if (eq) { ok = true; break; }
            }
        }
        if (!ok) return false;
    }
    return true;
}

static uint64_t scale_packed64(uint64_t v, uint8_t sc, int mh) {
    if (sc == 1) return v;
    uint64_t out = 0;
    for (int r = 0; r < mh; ++r) {
        uint8_t x = (v >> (2 * r)) & 3ULL;
        if (x) out |= uint64_t(MUL4[x][sc]) << (2 * r);
    }
    return out;
}

static int verify_one(const std::string& mat_path, int m0, int l, int border, int d_dual, int threads) {
    auto t0 = std::chrono::steady_clock::now();

    auto G = load_matrix(mat_path);
    int m = (int)G.size();
    int n = m ? (int)G[0].size() : 0;
    if (n != l * m0 + border || m <= 0 || m > 31 || n > MAX_N) {
        std::fprintf(stderr, "FAIL: invalid dimensions m=%d n=%d\n", m, n);
        return 1;
    }
    if (rank_gf4(G) != m) { std::fprintf(stderr, "FAIL: rank != %d\n", m); return 1; }
    if (!check_hso(G)) { std::fprintf(stderr, "FAIL: G * G^dagger != 0\n"); return 1; }
    if (!verify_shift_automorphism(G, m0, l)) { std::fprintf(stderr, "FAIL: shift isometry check failed\n"); return 1; }

    uint64_t C[4][MAX_N];
    for (int col = 0; col < n; ++col) {
        uint64_t v = 0;
        for (int r = 0; r < m; ++r) v |= uint64_t(CONJ4[G[r][col]]) << (2 * r);
        C[1][col] = v;
        C[2][col] = scale_packed64(v, 2, m);
        C[3][col] = scale_packed64(v, 3, m);
    }

    uint64_t big_sz = (d_dual >= 11) ? (1ULL << 26) : (1ULL << 24);
    CompactHash64 HT(big_sz);

    // Weight <= 4
    HT.clear();
    for (int i = 0; i < n; ++i) {
        if (C[1][i] == 0) return 2;
        for (int s = 1; s <= 3; ++s) if (HT.insert_unique(C[s][i])) return 2;
    }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            for (int s1 = 1; s1 <= 3; ++s1)
                for (int s2 = 1; s2 <= 3; ++s2) {
                    uint64_t v = C[s1][i] ^ C[s2][j];
                    if (v == 0 || HT.insert_unique(v)) return 2;
                }

    // Weight 5
    for (int b0 = 0; b0 < l; ++b0) {
        int i = b0 * m0;
        for (int j = i + 1; j < n; ++j)
            for (int sj = 1; sj <= 3; ++sj)
                for (int k = j + 1; k < n; ++k)
                    if (HT.contains(C[1][i] ^ C[sj][j] ^ C[1][k]) ||
                        HT.contains(C[1][i] ^ C[sj][j] ^ C[2][k]) ||
                        HT.contains(C[1][i] ^ C[sj][j] ^ C[3][k])) return 2;
    }

    // Weight 6
    if (d_dual >= 7) {
        HT.clear();
        for (int b0 = 0; b0 < l; ++b0) {
            int i = b0 * m0;
            for (int j = i + 1; j < n - 4; ++j)
                for (int sj = 1; sj <= 3; ++sj)
                    for (int k = j + 1; k < n - 3; ++k)
                        for (int sk = 1; sk <= 3; ++sk)
                            HT.insert_min(C[1][i] ^ C[sj][j] ^ C[sk][k], (uint8_t)k);
        }
        for (int a = 3; a < n - 2; ++a)
            for (int sa = 1; sa <= 3; ++sa)
                for (int b = a + 1; b < n - 1; ++b)
                    for (int sb = 1; sb <= 3; ++sb)
                        for (int c = b + 1; c < n; ++c)
                            if (HT.get_min(C[sa][a] ^ C[sb][b] ^ C[1][c]) < a ||
                                HT.get_min(C[sa][a] ^ C[sb][b] ^ C[2][c]) < a ||
                                HT.get_min(C[sa][a] ^ C[sb][b] ^ C[3][c]) < a) return 2;
    }

    // Weight 7: T3 (max_first = a) vs anchored L4
    if (d_dual >= 8) {
        HT.clear();
        for (int a = 4; a < n - 2; ++a)
            for (int sa = 1; sa <= 3; ++sa)
                for (int b = a + 1; b < n - 1; ++b)
                    for (int sb = 1; sb <= 3; ++sb)
                        for (int c = b + 1; c < n; ++c)
                            for (int sc = 1; sc <= 3; ++sc)
                                HT.insert_max(C[sa][a] ^ C[sb][b] ^ C[sc][c], (uint8_t)a);
        std::atomic<bool> bad{false};
        std::vector<std::pair<int,int>> tasks;
        for (int b0 = 0; b0 < l; ++b0)
            for (int j = b0 * m0 + 1; j < n - 5; ++j) tasks.push_back({b0 * m0, j});
        #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (size_t ti = 0; ti < tasks.size(); ++ti) {
            if (bad.load(std::memory_order_relaxed)) continue;
            int i = tasks[ti].first, j = tasks[ti].second;
            for (int sj = 1; sj <= 3; ++sj)
                for (int k = j + 1; k < n - 4; ++k)
                    for (int sk = 1; sk <= 3; ++sk)
                        for (int p = k + 1; p < n - 3; ++p)
                            if (HT.get_max(C[1][i] ^ C[sj][j] ^ C[sk][k] ^ C[1][p]) > p ||
                                HT.get_max(C[1][i] ^ C[sj][j] ^ C[sk][k] ^ C[2][p]) > p ||
                                HT.get_max(C[1][i] ^ C[sj][j] ^ C[sk][k] ^ C[3][p]) > p) {
                                bad.store(true, std::memory_order_relaxed);
                                break;
                            }
        }
        if (bad.load()) return 2;
    }

    // Weight 8: anchored L4 (min_last = p) vs R4
    if (d_dual >= 9) {
        int passes = (n <= 90) ? 1 : 2;
        uint64_t pmask = (uint64_t)(passes - 1);
        std::vector<std::pair<int,int>> tasks;
        for (int a = 4; a < n - 3; ++a)
            for (int b = a + 1; b < n - 2; ++b) tasks.push_back({a, b});
        for (int pass = 0; pass < passes; ++pass) {
            HT.clear();
            for (int b0 = 0; b0 < l; ++b0) {
                int i = b0 * m0;
                for (int j = i + 1; j < n - 6; ++j)
                    for (int sj = 1; sj <= 3; ++sj)
                        for (int k = j + 1; k < n - 5; ++k)
                            for (int sk = 1; sk <= 3; ++sk)
                                for (int p = k + 1; p < n - 4; ++p)
                                    for (int sp = 1; sp <= 3; ++sp) {
                                        uint64_t s = C[1][i] ^ C[sj][j] ^ C[sk][k] ^ C[sp][p];
                                        if ((s & pmask) == (uint64_t)pass) HT.insert_min(s, (uint8_t)p);
                                    }
            }
            std::atomic<bool> bad{false};
            #pragma omp parallel for schedule(dynamic, 2) num_threads(threads)
            for (size_t ti = 0; ti < tasks.size(); ++ti) {
                if (bad.load(std::memory_order_relaxed)) continue;
                int a = tasks[ti].first, b = tasks[ti].second;
                for (int sa = 1; sa <= 3; ++sa)
                    for (int sb = 1; sb <= 3; ++sb)
                        for (int c = b + 1; c < n - 1; ++c)
                            for (int sc = 1; sc <= 3; ++sc)
                                for (int d = c + 1; d < n; ++d)
                                    for (int sd = 1; sd <= 3; ++sd) {
                                        uint64_t s = C[sa][a] ^ C[sb][b] ^ C[sc][c] ^ C[sd][d];
                                        if ((s & pmask) == (uint64_t)pass && HT.get_min(s) < a) {
                                            bad.store(true, std::memory_order_relaxed);
                                            goto done8;
                                        }
                                    }
                done8:;
            }
            if (bad.load()) return 2;
        }
    }

    // Weight 9: R4 (max_first = a) vs anchored L5
    if (d_dual >= 10) {
        int passes = (n <= 58) ? 1 : ((n <= 75) ? 2 : 4);
        uint64_t pmask = (uint64_t)(passes - 1);
        std::vector<std::tuple<int,int,int>> tasks;
        for (int b0 = 0; b0 < l; ++b0)
            for (int j = b0 * m0 + 1; j < n - 7; ++j)
                for (int k = j + 1; k < n - 6; ++k) tasks.push_back({b0 * m0, j, k});
        for (int pass = 0; pass < passes; ++pass) {
            HT.clear();
            for (int a = 5; a < n - 3; ++a)
                for (int sa = 1; sa <= 3; ++sa)
                    for (int b = a + 1; b < n - 2; ++b)
                        for (int sb = 1; sb <= 3; ++sb)
                            for (int c = b + 1; c < n - 1; ++c)
                                for (int sc = 1; sc <= 3; ++sc)
                                    for (int d = c + 1; d < n; ++d)
                                        for (int sd = 1; sd <= 3; ++sd) {
                                            uint64_t s = C[sa][a] ^ C[sb][b] ^ C[sc][c] ^ C[sd][d];
                                            if ((s & pmask) == (uint64_t)pass) HT.insert_max(s, (uint8_t)a);
                                        }
            std::atomic<bool> bad{false};
            #pragma omp parallel for schedule(dynamic, 4) num_threads(threads)
            for (size_t ti = 0; ti < tasks.size(); ++ti) {
                if (bad.load(std::memory_order_relaxed)) continue;
                auto [i, j, k] = tasks[ti];
                for (int sj = 1; sj <= 3; ++sj)
                    for (int sk = 1; sk <= 3; ++sk)
                        for (int p = k + 1; p < n - 5; ++p)
                            for (int sp = 1; sp <= 3; ++sp)
                                for (int q = p + 1; q < n - 4; ++q)
                                    for (int sq = 1; sq <= 3; ++sq) {
                                        uint64_t s = C[1][i] ^ C[sj][j] ^ C[sk][k] ^ C[sp][p] ^ C[sq][q];
                                        if ((s & pmask) == (uint64_t)pass && HT.get_max(s) > q) {
                                            bad.store(true, std::memory_order_relaxed);
                                            goto done9;
                                        }
                                    }
                done9:;
            }
            if (bad.load()) return 2;
        }
    }

    // Weight 10: anchored L5 (min_last = q) vs R5
    if (d_dual >= 11) {
        int passes = (n <= 58) ? 1 : 2;
        uint64_t pmask = (uint64_t)(passes - 1);
        std::vector<std::tuple<int,int,int>> tasks;
        for (int a = 5; a < n - 4; ++a)
            for (int b = a + 1; b < n - 3; ++b)
                for (int c = b + 1; c < n - 2; ++c) tasks.push_back({a, b, c});
        for (int pass = 0; pass < passes; ++pass) {
            HT.clear();
            for (int b0 = 0; b0 < l; ++b0) {
                int i = b0 * m0;
                for (int j = i + 1; j < n - 8; ++j)
                    for (int sj = 1; sj <= 3; ++sj)
                        for (int k = j + 1; k < n - 7; ++k)
                            for (int sk = 1; sk <= 3; ++sk)
                                for (int p = k + 1; p < n - 6; ++p)
                                    for (int sp = 1; sp <= 3; ++sp)
                                        for (int q = p + 1; q < n - 5; ++q)
                                            for (int sq = 1; sq <= 3; ++sq) {
                                                uint64_t s = C[1][i] ^ C[sj][j] ^ C[sk][k] ^ C[sp][p] ^ C[sq][q];
                                                if ((s & pmask) == (uint64_t)pass) HT.insert_min(s, (uint8_t)q);
                                            }
            }
            std::atomic<bool> bad{false};
            #pragma omp parallel for schedule(dynamic, 4) num_threads(threads)
            for (size_t ti = 0; ti < tasks.size(); ++ti) {
                if (bad.load(std::memory_order_relaxed)) continue;
                auto [a, b, c] = tasks[ti];
                for (int sa = 1; sa <= 3; ++sa)
                    for (int sb = 1; sb <= 3; ++sb)
                        for (int sc = 1; sc <= 3; ++sc)
                            for (int d = c + 1; d < n - 1; ++d)
                                for (int sd = 1; sd <= 3; ++sd)
                                    for (int e = d + 1; e < n; ++e)
                                        for (int se = 1; se <= 3; ++se) {
                                            uint64_t s = C[sa][a] ^ C[sb][b] ^ C[sc][c] ^ C[sd][d] ^ C[se][e];
                                            if ((s & pmask) == (uint64_t)pass && HT.get_min(s) < a) {
                                                bad.store(true, std::memory_order_relaxed);
                                                goto done10;
                                            }
                                        }
                done10:;
            }
            if (bad.load()) return 2;
        }
    }

    // Must-fail mutation control
    auto G_mut = G;
    G_mut[m - 1][n - 1] ^= 1;
    if (check_hso(G_mut)) {
        std::fprintf(stderr, "FAIL: mutation control did not fail!\n");
        return 3;
    }

    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("[VERIFY PASS] %s | HSO [%d,%d]_4 | exact d(C^{perp_H}) >= %d | CRSS [[%d,%d,%d]]_2 (%.2fs)\n",
                mat_path.c_str(), n, m, d_dual, n, n - 2 * m, d_dual, el);
    return 0;
}

int main(int argc, char** argv) {
#ifdef _OPENMP
    int def_threads = omp_get_max_threads();
#else
    int def_threads = 1;
#endif
    if (argc == 1) {
        int rc1 = verify_one("codes/hso_56_22_dperp11.txt", 11, 5, 1, 11, def_threads);
        if (rc1 != 0) return rc1;
        int rc2 = verify_one("codes/hso_99_22_dperp9.txt", 11, 9, 0, 9, def_threads);
        if (rc2 != 0) return rc2;
        std::printf("ALL 2 HIGH-DISTANCE HSO CODES EXHAUSTIVELY CERTIFIED.\n");
        return 0;
    }
    if (argc < 6) {
        std::fprintf(stderr, "Usage: %s [<matrix_file> <m0> <l> <border_cols> <d_dual> [threads]]\n", argv[0]);
        return 1;
    }
    int threads = (argc >= 7) ? std::atoi(argv[6]) : def_threads;
    return verify_one(argv[1], std::atoi(argv[2]), std::atoi(argv[3]), std::atoi(argv[4]), std::atoi(argv[5]), threads);
}
