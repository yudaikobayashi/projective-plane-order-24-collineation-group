// row-search-a: the row problem of Section 5 of the paper (first implementation).
// Row 0 = starter S (pairs (a_k,b_k), k=0..m-1, m=(g-1)/2; vertex 2k+2 has c(0,.)=a_k, vertex 2k+3 has b_k; c(0,1)=0).
// For a column pair K (vertices w=2K+2, w'=2K+3; alpha=a_K=c(w,0), beta=b_K=c(w,1), c(w,w')=0) find all rows
// h(x)=c(w,x), x in the other pairs, with the NECESSARY conditions
//  (i)   h injective into Z_g \ {0,alpha,beta}
//  (ii)  p_x - h(x) pairwise distinct, in Z_g^* \ {+-beta}     (p_x = c(0,x))      [rows 0,w]
//  (iii) q_x - h(x) pairwise distinct, in Z_g^* \ {+-alpha}    (q_x = c(0,rho x))  [rows 1,w]
//  (iv)  +-(h(x)-h(rho x)) pairwise distinct classes, != class(alpha-beta)          [rows w,w']
// If some column pair K has no such row, the starter cannot be row 0 of a solution.
// usage:
//   row-search-a n stat first count           : per starter, tree size of every column (no cap)
//   row-search-a n run T r outfile survfile [K0] : starters idx % T == r; resumable; columns tried in order K0, K0+1, ...
// starters are read from starters<n>.txt (written by starters.cpp).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <vector>
#include <set>
#include "idle.h"
typedef uint32_t u32;
static int n, g, m, NC;
static u32 FULL;
static std::vector<std::vector<std::pair<int,int>>> starters;
static inline u32 rotl(u32 x, int b) { return b ? (((x << b) | (x >> (g - b))) & FULL) : x; }
static inline u32 rotr(u32 x, int b) { return b ? (((x >> b) | (x << (g - b))) & FULL) : x; }
static inline int md(int x) { return x < 0 ? x + g : (x >= g ? x - g : x); }
static int P[40], Q[40], H[40];
static u32 freeC, nD1, nD2, symCl;
static long long nodes, cap, nsol; static bool capped;
static std::vector<std::vector<int>> solbuf; static int keepsol = 0;
static void rec(int nass) {
    if (capped) return;
    if (++nodes > cap) { capped = true; return; }
    if (nass == NC) { nsol++; if ((int)solbuf.size() < keepsol) solbuf.push_back(std::vector<int>(H, H + NC)); return; }
    u32 al[40]; int bi = -1, best = 99;
    u32 o1 = 0, t1 = 0, o2 = 0, t2 = 0, o3 = 0, t3 = 0;
    for (int i = 0; i < NC; i++) if (H[i] < 0) {
        u32 a = freeC & rotl(nD1, P[i]) & rotl(nD2, Q[i]);
        if (H[i ^ 1] >= 0) a &= rotl(symCl, H[i ^ 1]);
        if (!a) return;
        al[i] = a; int pc = __builtin_popcount(a);
        if (pc < best) { best = pc; bi = i; }
        t1 |= o1 & a; o1 |= a;
        u32 d1 = rotr(a, P[i]); t2 |= o2 & d1; o2 |= d1;
        u32 d2 = rotr(a, Q[i]); t3 |= o3 & d2; o3 |= d2;
    }
    if (o1 != freeC || o2 != nD1 || o3 != nD2) return;
    u32 dom = al[bi];
    if (best > 1) {
        u32 s = o1 & ~t1;
        if (s) { int a = __builtin_ctz(s); for (int i = 0; i < NC; i++) if (H[i] < 0 && (al[i] >> a & 1)) { bi = i; dom = 1u << a; break; } }
        else if ((s = o2 & ~t2)) { int e = __builtin_ctz(s); for (int i = 0; i < NC; i++) if (H[i] < 0 && (rotr(al[i], P[i]) >> e & 1)) { bi = i; dom = 1u << md(e + P[i]); break; } }
        else if ((s = o3 & ~t3)) { int e = __builtin_ctz(s); for (int i = 0; i < NC; i++) if (H[i] < 0 && (rotr(al[i], Q[i]) >> e & 1)) { bi = i; dom = 1u << md(e + Q[i]); break; } }
    }
    int i = bi;
    u32 sC = freeC, s1 = nD1, s2 = nD2, sS = symCl;
    for (u32 mm = dom; mm; mm &= mm - 1) {
        int a = __builtin_ctz(mm);
        H[i] = a; freeC = sC & ~(1u << a); nD1 = s1 & ~(1u << md(a - P[i])); nD2 = s2 & ~(1u << md(a - Q[i]));
        if (H[i ^ 1] >= 0) { int d = md(a - H[i ^ 1]); symCl = sS & ~(1u << d) & ~(1u << md(g - d)); }
        rec(nass + 1);
        if (capped) break;
    }
    H[i] = -1; freeC = sC; nD1 = s1; nD2 = s2; symCl = sS;
}
// set up column pair K of starter s; returns false if trivially impossible
static void setup(const std::vector<std::pair<int,int>>& s, int K) {
    int al = s[K].first, be = s[K].second; NC = 0;
    for (int k = 0; k < m; k++) if (k != K) { P[NC] = s[k].first; Q[NC] = s[k].second; NC++; P[NC] = s[k].second; Q[NC] = s[k].first; NC++; }
    for (int i = 0; i < NC; i++) H[i] = -1;
    freeC = FULL & ~1u & ~(1u << al) & ~(1u << be);
    // free D1 = Z_g^* \ {+-beta}; nD1 has bit e iff -e in freeD1 (symmetric set => same mask)
    nD1 = FULL & ~1u & ~(1u << be) & ~(1u << (g - be));
    nD2 = FULL & ~1u & ~(1u << al) & ~(1u << (g - al));
    int d = md(al - be);
    symCl = FULL & ~1u & ~(1u << d) & ~(1u << (g - d));
}
static double cpu_sec() { return (double)clock() / CLOCKS_PER_SEC; }
int main(int argc, char** argv) {
    go_idle();
    n = atoi(argv[1]); g = n - 1; m = (g - 1) / 2; FULL = (1u << g) - 1;
    { char fn[64]; sprintf(fn, "starters%d.txt", n); FILE* f = fopen(fn, "r"); if (!f) { fprintf(stderr, "no %s\n", fn); return 1; }
      int x, y; std::vector<std::pair<int,int>> s; while (fscanf(f, "%d %d", &x, &y) == 2) { s.push_back({x, y}); if ((int)s.size() == m) { starters.push_back(s); s.clear(); } } fclose(f); }
    const char* mode = argv[2];
    if (!strcmp(mode, "stat")) {
        int first = atoi(argv[3]), count = atoi(argv[4]); int step = argc > 5 ? atoi(argv[5]) : 1;
        for (int t = 0; t < count; t++) {
            int s = first + t * step; if (s >= (int)starters.size()) break;
            printf("S %d:", s); long long mn = -1;
            for (int K = 0; K < m; K++) { setup(starters[s], K); nodes = 0; nsol = 0; cap = (long long)4e18; capped = false; rec(0); printf(" %lld/%lld", nodes, nsol); if (mn < 0 || nodes < mn) mn = nodes; }
            printf("  min %lld cpu %.2f\n", mn, cpu_sec()); fflush(stdout);
        }
        return 0;
    }
    if (!strcmp(mode, "run")) {
        int T = atoi(argv[3]), R = atoi(argv[4]);
        int K0 = argc > 7 ? atoi(argv[7]) : 0;
        std::set<int> done;
        { FILE* f = fopen(argv[5], "r"); if (f) { char line[512]; while (fgets(line, sizeof line, f)) { int s; if (sscanf(line, "S %d", &s) == 1 && strstr(line, "end")) done.insert(s); } fclose(f); } }
        FILE* outf = fopen(argv[5], "a"); FILE* sf = fopen(argv[6], "a");
        long long totnodes = 0; int cntS = 0, alive = 0; clock_t t0 = clock();
        for (int s = R; s < (int)starters.size(); s += T) {
            if (done.count(s)) continue;
            // columns K0, K0+1, ... (no cap); a column with 0 rows kills the starter
            std::vector<long long> res(m, -1);
            std::vector<std::vector<std::vector<int>>> sols(m);
            long long used = 0; int deadK = -1;
            for (int j = 0; j < m && deadK < 0; j++) {
                int K = (K0 + j) % m;
                setup(starters[s], K); nodes = 0; nsol = 0; cap = (long long)4e18; capped = false; solbuf.clear(); keepsol = 1000000; rec(0); used += nodes;
                res[K] = nsol; sols[K] = solbuf; if (nsol == 0) deadK = K;
            }
            totnodes += used; cntS++;
            if (deadK >= 0) fprintf(outf, "S %d dead K %d nodes %lld end\n", s, deadK, used);
            else {
                int bK = 0; for (int K = 1; K < m; K++) if (res[K] < res[bK]) bK = K;
                alive++;
                fprintf(outf, "S %d ALIVE K %d rows %lld nodes %lld end\n", s, bK, res[bK], used);
                for (auto& h : sols[bK]) { fprintf(sf, "%d %d", s, bK); for (int v : h) fprintf(sf, " %d", v); fprintf(sf, "\n"); }
                fflush(sf);
            }
            if (cntS % 64 == 0) fflush(outf);
        }
        fflush(outf);
        printf("DONE n=%d T=%d R=%d starters_now=%d alive=%d nodes=%lld wall=%.1fs cpu=%.1fs\n", n, T, R, cntS, alive, totnodes, (double)(clock() - t0) / CLOCKS_PER_SEC, cpu_sec());
        return 0;
    }
    return 0;
}
