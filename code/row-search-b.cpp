// row-search-b: the row problem of Section 5 of the paper (second implementation, written from the statement
// of the problem without reference to row-search-a; bitmask search with forcing).
#include "idle.h"
#include <cstdio>
#include <ctime>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <vector>
#include <set>
#include <fstream>
#include <sstream>
#include <iostream>
typedef uint32_t u32;

static int n, g, m, NC;
static u32 FULL;
static int P[32], Q[32];          // column x: (p,q); partner of x is x^1
static int H[32];                 // current colours
static long long cnt, nodes;
static bool listing;
static std::vector<std::vector<int>> rowsOut;

static inline u32 rot(u32 x, int s) { return ((x << s) | (x >> (g - s))) & FULL; }
static inline int md(int a) { a %= g; return a < 0 ? a + g : a; }

// Fc: free colours.  R1: free values of c-p (= -(p-c)).  R2: free values of c-q.
// Ks: symmetric set of free pair differences.  un: unassigned columns.
struct St { u32 Fc, R1, R2, Ks, un; };

static inline u32 domain(const St& s, int x) {
    u32 d = s.Fc & rot(s.R1, P[x]) & rot(s.R2, Q[x]);
    int y = x ^ 1;
    if (!((s.un >> y) & 1)) d &= rot(s.Ks, H[y]);
    return d;
}
static inline void assign(St& s, int x, int c) {
    s.Fc ^= 1u << c;
    s.R1 ^= 1u << md(c - P[x]);
    s.R2 ^= 1u << md(c - Q[x]);
    s.un ^= 1u << x;
    H[x] = c;
    int y = x ^ 1;
    if (!((s.un >> y) & 1)) {
        int d = md(c - H[y]);
        s.Ks &= ~((1u << d) | (1u << (g - d)));
    }
}

static void search(St s) {
    nodes++;
    u32 D[32];
    for (;;) {
        bool changed = false;
        u32 o0 = 0, t0 = 0, o1 = 0, t1 = 0, o2 = 0, t2 = 0;
        int best = -1, bestn = 99;
        for (u32 u = s.un; u; u &= u - 1) {
            int x = __builtin_ctz(u);
            u32 d = domain(s, x);
            if (!d) return;
            if (!(d & (d - 1))) { assign(s, x, __builtin_ctz(d)); changed = true; continue; }
            D[x] = d;
            t0 |= o0 & d; o0 |= d;
            u32 e = rot(d, g - P[x]); t1 |= o1 & e; o1 |= e;
            e = rot(d, g - Q[x]);     t2 |= o2 & e; o2 |= e;
            int c = __builtin_popcount(d);
            if (c < bestn) { bestn = c; best = x; }
        }
        if (changed) continue;
        if (!s.un) {
            cnt++;
            if (listing) rowsOut.push_back(std::vector<int>(H, H + NC));
            return;
        }
        if (o0 != s.Fc || o1 != s.R1 || o2 != s.R2) return;
        u32 un0 = s.un;
        // colours with a single possible column
        for (u32 f = o0 & ~t0; f; f &= f - 1) {
            int c = __builtin_ctz(f), x = -1;
            for (u32 u = un0; u; u &= u - 1) { int y = __builtin_ctz(u); if ((D[y] >> c) & 1) { x = y; break; } }
            if (!((s.un >> x) & 1)) { if (H[x] != c) return; continue; }
            if (!((domain(s, x) >> c) & 1)) return;
            assign(s, x, c); changed = true;
        }
        // first differences with a single possible column
        for (u32 f = o1 & ~t1; f; f &= f - 1) {
            int e = __builtin_ctz(f), x = -1;
            for (u32 u = un0; u; u &= u - 1) { int y = __builtin_ctz(u); if ((D[y] >> md(e + P[y])) & 1) { x = y; break; } }
            int c = md(e + P[x]);
            if (!((s.un >> x) & 1)) { if (H[x] != c) return; continue; }
            if (!((domain(s, x) >> c) & 1)) return;
            assign(s, x, c); changed = true;
        }
        // second differences with a single possible column
        for (u32 f = o2 & ~t2; f; f &= f - 1) {
            int e = __builtin_ctz(f), x = -1;
            for (u32 u = un0; u; u &= u - 1) { int y = __builtin_ctz(u); if ((D[y] >> md(e + Q[y])) & 1) { x = y; break; } }
            int c = md(e + Q[x]);
            if (!((s.un >> x) & 1)) { if (H[x] != c) return; continue; }
            if (!((domain(s, x) >> c) & 1)) return;
            assign(s, x, c); changed = true;
        }
        if (changed) continue;
        // branch on the column with the smallest domain
        for (u32 d = D[best]; d; d &= d - 1) {
            St t = s;
            assign(t, best, __builtin_ctz(d));
            search(t);
        }
        return;
    }
}

// final direct verification of a row against (i)-(iv)
static bool verifyRow(const std::vector<int>& h, int al, int be) {
    std::vector<int> a(g, 0), b(g, 0), c(g, 0), k(g, 0);
    for (int x = 0; x < NC; x++) {
        int v = h[x];
        if (v == 0 || v == al || v == be || a[v]++) return false;
        int d = md(P[x] - v);
        if (d == 0 || d == be || d == g - be || b[d]++) return false;
        d = md(Q[x] - v);
        if (d == 0 || d == al || d == g - al || c[d]++) return false;
    }
    int f = md(al - be);
    for (int x = 0; x < NC; x += 2) {
        int d = md(h[x] - h[x + 1]);
        if (d == 0 || d == f || d == g - f || k[d] || k[g - d]) return false;
        k[d] = 1;
    }
    return true;
}

static long long solve(const std::vector<int>& S, int K, bool list) {
    int al = S[2 * K], be = S[2 * K + 1];
    int x = 0;
    for (int k = 0; k < m; k++) {
        if (k == K) continue;
        P[x] = S[2 * k]; Q[x] = S[2 * k + 1]; x++;
        P[x] = S[2 * k + 1]; Q[x] = S[2 * k]; x++;
    }
    St s;
    s.Fc = FULL & ~(1u | (1u << al) | (1u << be));
    s.R1 = FULL & ~(1u | (1u << be) | (1u << (g - be)));
    s.R2 = FULL & ~(1u | (1u << al) | (1u << (g - al)));
    int f = md(al - be);
    s.Ks = FULL & ~(1u | (1u << f) | (1u << (g - f)));
    s.un = (NC >= 32) ? 0xffffffffu : ((1u << NC) - 1);
    cnt = 0; listing = list; rowsOut.clear();
    search(s);
    if (list) {
        for (auto& r : rowsOut) if (!verifyRow(r, al, be)) { fprintf(stderr, "INTERNAL ERROR: invalid row\n"); exit(3); }
    }
    return cnt;
}

static std::vector<std::vector<int>> readStarters(const char* fn) {
    std::vector<std::vector<int>> v;
    std::ifstream in(fn);
    if (!in) { fprintf(stderr, "cannot open %s\n", fn); exit(2); }
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        std::vector<int> S; int a;
        while (ss >> a) S.push_back(a);
        if (S.empty()) continue;
        if ((int)S.size() != 2 * m) { fprintf(stderr, "bad starter line %d\n", (int)v.size()); exit(2); }
        std::vector<int> seen(g, 0), dif(g, 0);
        for (int k = 0; k < m; k++) {
            int p = S[2 * k], q = S[2 * k + 1];
            if (p <= 0 || q >= g || p >= q || seen[p]++ || seen[q]++) { fprintf(stderr, "bad starter %d\n", (int)v.size()); exit(2); }
            if (dif[q - p]++ || dif[g - (q - p)]++) { fprintf(stderr, "bad starter (diff) %d\n", (int)v.size()); exit(2); }
        }
        v.push_back(S);
    }
    return v;
}

static double cpuSec() { return (double)clock() / CLOCKS_PER_SEC; }

int main(int argc, char** argv) {
    go_idle();
    if (argc < 4) {
        fprintf(stderr, "usage: row-search-b <n> <starters> count <first> <num> [step [K]]\n"
                        "       row-search-b <n> <starters> run <T> <r> <outfile> <survfile> <K0>\n"
                        "       row-search-b <n> <starters> list <s> <K>\n");
        return 1;
    }
    n = atoi(argv[1]); g = n - 1; m = (g - 1) / 2; NC = 2 * (m - 1);
    if (n < 6 || n > 32 || (n & 1)) { fprintf(stderr, "bad n\n"); return 1; }
    FULL = (1u << g) - 1;
    auto ST = readStarters(argv[2]);
    int NS = (int)ST.size();
    std::string mode = argv[3];

    if (mode == "count") {
        if (argc < 6) return 1;
        int first = atoi(argv[4]), num = atoi(argv[5]);
        int step = argc > 6 ? atoi(argv[6]) : 1;
        int onlyK = argc > 7 ? atoi(argv[7]) : -1;
        for (int i = 0, s = first; i < num && s < NS; i++, s += step) {
            printf("S %d:", s);
            for (int K = 0; K < m; K++) {
                if (onlyK >= 0 && K != onlyK) continue;
                double t0 = cpuSec(); nodes = 0;
                long long c = solve(ST[s], K, false);
                printf(" %lld", c);
                fprintf(stderr, "S %d K %d rows %lld nodes %lld cpu %.3f\n", s, K, c, nodes, cpuSec() - t0);
            }
            printf("\n"); fflush(stdout);
        }
        return 0;
    }
    if (mode == "list") {
        int s = atoi(argv[4]), K = atoi(argv[5]);
        solve(ST[s], K, true);
        for (auto& r : rowsOut) { printf("%d %d", s, K); for (int v : r) printf(" %d", v); printf("\n"); }
        return 0;
    }
    if (mode == "run") {
        if (argc < 9) return 1;
        int T = atoi(argv[4]), r = atoi(argv[5]);
        const char* outfn = argv[6]; const char* survfn = argv[7];
        int K0 = atoi(argv[8]) % m;
        std::vector<char> done(NS, 0);
        bool needNL = false;
        {   // resume: trust only complete lines "S <s> ... end"
            std::ifstream in(outfn, std::ios::binary);
            if (in) {
                std::string all((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
                if (!all.empty() && all.back() != '\n') needNL = true;
                std::istringstream ls(all); std::string line;
                while (std::getline(ls, line)) {
                    while (!line.empty() && (line.back() == '\r' || line.back() == ' ')) line.pop_back();
                    std::istringstream ss(line); std::string tok; std::vector<std::string> w;
                    while (ss >> tok) w.push_back(tok);
                    if (w.size() < 6 || w[0] != "S" || w.back() != "end") continue;
                    if (w[2] != "dead" && w[2] != "ALIVE") continue;
                    char* e; long s = strtol(w[1].c_str(), &e, 10);
                    if (*e || s < 0 || s >= NS) continue;
                    done[s] = 1;
                }
            }
        }
        {   // drop survivor rows of starters of this residue class that are not recorded as done
            std::ifstream in(survfn, std::ios::binary);
            if (in) {
                std::string all((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
                in.close();
                std::string keep; bool drop = false; size_t pos = 0;
                while (pos < all.size()) {
                    size_t e = all.find('\n', pos);
                    if (e == std::string::npos) { drop = true; break; }   // incomplete last line
                    std::string line = all.substr(pos, e - pos + 1);
                    int s = -1;
                    if (sscanf(line.c_str(), "%d", &s) == 1 && s >= 0 && s < NS && (s % T != r || done[s])) keep += line;
                    else drop = true;
                    pos = e + 1;
                }
                if (drop) {
                    std::string tmp = std::string(survfn) + ".tmp";
                    FILE* f = fopen(tmp.c_str(), "wb");
                    if (!f) { fprintf(stderr, "cannot write %s\n", tmp.c_str()); return 2; }
                    fwrite(keep.data(), 1, keep.size(), f); fclose(f);
                    remove(survfn); if (rename(tmp.c_str(), survfn)) { fprintf(stderr, "cannot replace %s\n", survfn); return 2; }
                }
            }
        }
        FILE* fo = fopen(outfn, "ab"); FILE* fs = fopen(survfn, "ab");
        if (!fo || !fs) { fprintf(stderr, "cannot open output files\n"); return 2; }
        if (needNL) fprintf(fo, "\n");
        int since = 0; long long nd = 0, na = 0;
        std::vector<long long> c(m);
        for (int s = 0; s < NS; s++) {
            if (s % T != r || done[s]) continue;
            int deadK = -1;
            for (int i = 0; i < m; i++) {
                int K = (K0 + i) % m;
                c[K] = solve(ST[s], K, false);
                if (c[K] == 0) { deadK = K; break; }
            }
            if (deadK >= 0) { fprintf(fo, "S %d dead K %d end\n", s, deadK); nd++; }
            else {
                int Kb = 0;
                for (int K = 1; K < m; K++) if (c[K] < c[Kb]) Kb = K;
                long long cc = solve(ST[s], Kb, true);
                for (auto& row : rowsOut) { fprintf(fs, "%d %d", s, Kb); for (int v : row) fprintf(fs, " %d", v); fprintf(fs, "\n"); }
                fflush(fs);
                fprintf(fo, "S %d ALIVE K %d rows %lld end\n", s, Kb, cc);
                fflush(fo); na++;
            }
            if (++since >= 50) { fflush(fs); fflush(fo); since = 0; }
        }
        fclose(fs); fclose(fo);
        fprintf(stderr, "run finished: this session dead %lld alive %lld, cpu %.1f s\n", nd, na, cpuSec());
        return 0;
    }
    fprintf(stderr, "unknown mode\n");
    return 1;
}
