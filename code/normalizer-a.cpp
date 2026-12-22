// normalizer-a: search for the symmetric normal form (Section 2 of the paper) of a
// plane of order n with a (C,a)-homology group of order g = n-1, invariant under
// c(rho u, rho w) = k * c(u,w) + 0 (mod g), rho a permutation of vertices 1..n
// (vertex 0 = the special index, fixed by rho). No other symmetry breaking.
// usage: normalizer-a n k cycles [solfile]
//   cycles: rho as a string of cycles over 1..n, e.g. "1|2|3,4,5|6,7,8" (each cycle u -> next)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <vector>
#include <string>
#include "idle.h"
typedef uint32_t u32;
static int n, g, K;
static int rho[40];
static int c[40][40];
static u32 rowused[40];
static u32 used[40][40];
static long long sols = 0, nodes = 0;
static u32 FULL; static FILE* solf = 0;
static inline u32 rot(u32 m, int b) { b %= g; if (b < 0) b += g; if (!b) return m; return ((m << b) | (m >> (g - b))) & FULL; }
static u32 domain(int j, int i) {
    u32 forb = rowused[j] | rowused[i];
    for (int k = 1; k <= n; k++) {
        if (k == j || k == i) continue;
        if (c[j][k] >= 0) forb |= rot(used[i][k], c[j][k]);
        if (c[i][k] >= 0) forb |= rot(used[j][k], c[i][k]);
    }
    return FULL & ~forb;
}
static void setc(int j, int i, int a) {
    c[j][i] = c[i][j] = a; rowused[j] |= 1u << a; rowused[i] |= 1u << a;
    for (int k = 1; k <= n; k++) {
        if (k == j || k == i) continue;
        if (c[j][k] >= 0) { int d = ((a - c[j][k]) % g + g) % g; used[i][k] |= 1u << d; used[k][i] |= 1u << ((g - d) % g); }
        if (c[i][k] >= 0) { int d = ((a - c[i][k]) % g + g) % g; used[j][k] |= 1u << d; used[k][j] |= 1u << ((g - d) % g); }
    }
}
static void unsetc(int j, int i) {
    int a = c[j][i]; c[j][i] = c[i][j] = -1; rowused[j] &= ~(1u << a); rowused[i] &= ~(1u << a);
    for (int k = 1; k <= n; k++) {
        if (k == j || k == i) continue;
        if (c[j][k] >= 0) { int d = ((a - c[j][k]) % g + g) % g; used[i][k] &= ~(1u << d); used[k][i] &= ~(1u << ((g - d) % g)); }
        if (c[i][k] >= 0) { int d = ((a - c[i][k]) % g + g) % g; used[j][k] &= ~(1u << d); used[k][j] &= ~(1u << ((g - d) % g)); }
    }
}
// set the orbit of edge {j,i} with colour a: {rho^t j, rho^t i} gets K^t a.
static int st[1024][2]; static int sp = 0;
static bool setorb(int j, int i, int a) {
    int base = sp; int u = j, w = i, col = a;
    while (true) {
        if (c[u][w] >= 0) { if (c[u][w] != col) goto fail; break; }
        if (!((domain(u, w) >> col) & 1)) goto fail;
        setc(u, w, col); st[sp][0] = u; st[sp][1] = w; sp++;
        u = rho[u]; w = rho[w]; col = (int)((long long)col * K % g);
    }
    // orbit closed at an edge already set: must be the start edge or consistent
    return true;
fail:
    while (sp > base) { sp--; unsetc(st[sp][0], st[sp][1]); }
    return false;
}
static void unsetorb(int base) { while (sp > base) { sp--; unsetc(st[sp][0], st[sp][1]); } }
static bool full_check() {
    for (int u = 1; u <= n; u++) for (int w = 1; w <= n; w++) if (u != w) {
        u32 m = 0;
        for (int x = 1; x <= n; x++) if (x != u && x != w) { int d = ((c[x][u] - c[x][w]) % g + g) % g; if (d == 0 || (m >> d & 1)) return false; m |= 1u << d; }
    }
    for (int u = 1; u <= n; u++) { u32 m = 0; for (int x = 1; x <= n; x++) if (x != u) m |= 1u << c[u][x]; if (m != FULL) return false; }
    for (int u = 1; u <= n; u++) for (int w = 1; w <= n; w++) if (u != w && c[rho[u]][rho[w]] != (int)((long long)c[u][w] * K % g)) return false;
    return true;
}
static void rec() {
    nodes++;
    int bj = -1, bi = -1, best = 99; u32 bdom = 0;
    for (int j = 1; j <= n; j++) for (int i = j + 1; i <= n; i++) if (c[j][i] < 0) {
        u32 d = domain(j, i); int pc = __builtin_popcount(d);
        if (pc == 0) return;
        if (pc < best) { best = pc; bj = j; bi = i; bdom = d; if (pc == 1) goto ch; }
    }
ch:
    if (bj < 0) {
        if (!full_check()) { fprintf(stderr, "internal error: leaf fails check\n"); exit(3); }
        sols++;
        if (solf) { for (int j = 1; j <= n; j++) for (int i = j + 1; i <= n; i++) fprintf(solf, "%d ", c[j][i]); fprintf(solf, "\n"); fflush(solf); }
        return;
    }
    for (int a = 0; a < g; a++) if (bdom >> a & 1) {
        int base = sp;
        if (!setorb(bj, bi, a)) continue;
        rec(); unsetorb(base);
    }
}
int main(int argc, char** argv) {
    go_idle();
    n = atoi(argv[1]); g = n - 1; K = ((atoi(argv[2]) % g) + g) % g; FULL = (1u << g) - 1;
    for (int v = 0; v <= n; v++) rho[v] = v;
    std::string s = argv[3]; std::vector<int> cyc; int num = 0; bool innum = false;
    auto flush = [&]() { if (!cyc.empty()) { for (size_t t = 0; t < cyc.size(); t++) rho[cyc[t]] = cyc[(t + 1) % cyc.size()]; cyc.clear(); } };
    for (size_t p = 0; p <= s.size(); p++) {
        char ch = p < s.size() ? s[p] : '|';
        if (ch >= '0' && ch <= '9') { num = num * 10 + (ch - '0'); innum = true; }
        else { if (innum) cyc.push_back(num); num = 0; innum = false; if (ch == '|') flush(); }
    }
    { bool seen[40] = {}; for (int v = 1; v <= n; v++) { if (rho[v] < 1 || rho[v] > n || seen[rho[v]]) { printf("bad permutation\n"); return 1; } seen[rho[v]] = true; } }
    if (argc > 4) solf = fopen(argv[4], "w");
    memset(c, -1, sizeof c);
    clock_t t0 = clock();
    rec();
    printf("n=%d k=%d rho=%s sols=%lld nodes=%lld time=%.1fs\n", n, K, argv[3], sols, nodes, (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
