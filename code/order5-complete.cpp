// order5-complete: homology psi of order g = n-1 (centre P, axis L) commuting with a collineation tau
// that is semiregular on the n+1 points of L (B orbits of length T, B*T = n+1).
// Formulation: rows = lines through P, columns = points of L,
// W[r][c] in Z_g (hole when c = r cap L), and for rows r != r' the differences
// W[r][c] - W[r'][c] over common columns are all distinct (= Z_g).
// tau-invariance: W[(i,t)][(j,s)] = phi[i][j][s-t]; holes phi[i][i][0].
// Normalisation: phi[i][0][0] = 0 (i >= 1), phi[0][j][0] = 0 (j >= 1),
// phi[0][0][1] = 0 (if T > 1), first free cell (in fixed order) in {0,1} (multiplier).
// Column condition (dual) used for pruning as well.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <ctime>
#include "idle.h"
#include <vector>
typedef uint32_t u32;
static int n, g, B, T, V;
static int W[40][40];            // -1 unknown, -2 hole
static u32 rd[40][40];           // row pair differences used (r<r')
static u32 cd[40][40];           // column pair differences used
static int cellorb[40][40];      // orbit id of cell
static int norb; static int orb_i[2000], orb_j[2000], orb_s[2000];
static long long nodes = 0, sols = 0;
static inline int R(int i, int t) { return i * T + ((t % T) + T) % T; }
static inline int md(int x) { x %= g; return x < 0 ? x + g : x; }
// assign value v to all cells of orbit o; returns false (and undoes) if conflict
static int stk[4000]; static int sp = 0;
static bool place_cell(int r, int c, int v) {
    // row pairs
    for (int r2 = 0; r2 < V; r2++) if (r2 != r && W[r2][c] >= 0) {
        int d = md(v - W[r2][c]); int a = r < r2 ? r : r2, b = r < r2 ? r2 : r; int dd = r < r2 ? d : md(-d);
        if (rd[a][b] >> dd & 1) return false;
    }
    for (int c2 = 0; c2 < V; c2++) if (c2 != c && W[r][c2] >= 0) {
        int d = md(v - W[r][c2]); int a = c < c2 ? c : c2, b = c < c2 ? c2 : c; int dd = c < c2 ? d : md(-d);
        if (cd[a][b] >> dd & 1) return false;
    }
    for (int r2 = 0; r2 < V; r2++) if (r2 != r && W[r2][c] >= 0) {
        int d = md(v - W[r2][c]); int a = r < r2 ? r : r2, b = r < r2 ? r2 : r; int dd = r < r2 ? d : md(-d);
        rd[a][b] |= 1u << dd;
    }
    for (int c2 = 0; c2 < V; c2++) if (c2 != c && W[r][c2] >= 0) {
        int d = md(v - W[r][c2]); int a = c < c2 ? c : c2, b = c < c2 ? c2 : c; int dd = c < c2 ? d : md(-d);
        cd[a][b] |= 1u << dd;
    }
    W[r][c] = v; return true;
}
static void unplace_cell(int r, int c) {
    int v = W[r][c]; W[r][c] = -1;
    for (int r2 = 0; r2 < V; r2++) if (r2 != r && W[r2][c] >= 0) {
        int d = md(v - W[r2][c]); int a = r < r2 ? r : r2, b = r < r2 ? r2 : r; int dd = r < r2 ? d : md(-d);
        rd[a][b] &= ~(1u << dd);
    }
    for (int c2 = 0; c2 < V; c2++) if (c2 != c && W[r][c2] >= 0) {
        int d = md(v - W[r][c2]); int a = c < c2 ? c : c2, b = c < c2 ? c2 : c; int dd = c < c2 ? d : md(-d);
        cd[a][b] &= ~(1u << dd);
    }
}
static bool place_orb(int o, int v) {
    int base = sp; int i = orb_i[o], j = orb_j[o], s = orb_s[o];
    for (int t = 0; t < T; t++) {
        int r = R(i, t), c = R(j, t + s);
        if (!place_cell(r, c, v)) { while (sp > base) { sp--; unplace_cell(stk[sp] / 64, stk[sp] % 64); } return false; }
        stk[sp++] = r * 64 + c;
    }
    return true;
}
static void unplace_orb(int base) { while (sp > base) { sp--; unplace_cell(stk[sp] / 64, stk[sp] % 64); } }
static bool orbfree[2000];
static int domain_orb(int o, u32* out) {
    // values v such that the first cell of the orbit is consistent (cheap check), all cells checked on placement
    int i = orb_i[o], j = orb_j[o], s = orb_s[o]; u32 forb = 0;
    for (int t = 0; t < T; t++) {
        int r = R(i, t), c = R(j, t + s);
        for (int r2 = 0; r2 < V; r2++) if (r2 != r && W[r2][c] >= 0) {
            int a = r < r2 ? r : r2, b = r < r2 ? r2 : r; u32 m = rd[a][b];
            // forbidden v: (r<r2) v - W[r2][c] in m ; (r>r2) W[r2][c] - v in m
            for (u32 mm = m; mm; mm &= mm - 1) { int d = __builtin_ctz(mm); int v = r < r2 ? md(d + W[r2][c]) : md(W[r2][c] - d); forb |= 1u << v; }
        }
        for (int c2 = 0; c2 < V; c2++) if (c2 != c && W[r][c2] >= 0) {
            int a = c < c2 ? c : c2, b = c < c2 ? c2 : c; u32 m = cd[a][b];
            for (u32 mm = m; mm; mm &= mm - 1) { int d = __builtin_ctz(mm); int v = c < c2 ? md(d + W[r][c2]) : md(W[r][c2] - d); forb |= 1u << v; }
        }
    }
    u32 full = (g == 32) ? 0xffffffffu : ((1u << g) - 1);
    *out = full & ~forb; return __builtin_popcount(*out);
}
static bool check_all() {
    for (int r = 0; r < V; r++) for (int r2 = r + 1; r2 < V; r2++) { u32 m = 0; int cnt = 0;
        for (int c = 0; c < V; c++) if (W[r][c] >= 0 && W[r2][c] >= 0) { int d = md(W[r][c] - W[r2][c]); if (m >> d & 1) return false; m |= 1u << d; cnt++; }
        if (cnt != g) return false; }
    return true;
}
static int firstfree = -1; static FILE* solf = 0;
static void rec() {
    nodes++;
    int best = 99, bo = -1; u32 bd = 0;
    for (int o = 0; o < norb; o++) if (orbfree[o]) { u32 d; int pc = domain_orb(o, &d); if (o == firstfree) { d &= 3; pc = __builtin_popcount(d); }
        if (pc == 0) return; if (pc < best) { best = pc; bo = o; bd = d; if (pc == 1) break; } }
    if (bo < 0) { if (!check_all()) { fprintf(stderr, "leaf check failed\n"); exit(3); } sols++;
        if (solf) { for (int r = 0; r < V; r++) { for (int c = 0; c < V; c++) fprintf(solf, "%d ", W[r][c]); } fprintf(solf, "\n"); fflush(solf); } return; }
    orbfree[bo] = false;
    for (int v = 0; v < g; v++) if (bd >> v & 1) { int base = sp; if (!place_orb(bo, v)) continue; rec(); unplace_orb(base); }
    orbfree[bo] = true;
}
static double est_sum, prodw;
static void rec_est() {
    est_sum += prodw;
    int best = 99, bo = -1; u32 bd = 0;
    for (int o = 0; o < norb; o++) if (orbfree[o]) { u32 d; int pc = domain_orb(o, &d); if (o == firstfree) { d &= 3; pc = __builtin_popcount(d); }
        if (pc == 0) return; if (pc < best) { best = pc; bo = o; bd = d; if (pc == 1) break; } }
    if (bo < 0) return;
    int ok[40], cnt = 0;
    for (int v = 0; v < g; v++) if (bd >> v & 1) { int base = sp; if (place_orb(bo, v)) { ok[cnt++] = v; unplace_orb(base); } }
    if (!cnt) return;
    orbfree[bo] = false; int v = ok[rand() % cnt]; prodw *= cnt; int base = sp; place_orb(bo, v); rec_est(); unplace_orb(base); orbfree[bo] = true;
}


// ---------------- phase 2: complete each phase-1 leaf (row block 0 fixed, from order5-seeds-a) -----------------
// usage: order5-complete n B T leaves.txt est lo hi probes seed | run lo hi done.txt [sol.txt]
static int findo2(int i, int j, int s) { for (int o = 0; o < norb; o++) if (orb_i[o] == i && orb_j[o] == j && orb_s[o] == s) return o; return -1; }
int main(int argc, char** argv) {
    go_idle();
    n = atoi(argv[1]); B = atoi(argv[2]); T = atoi(argv[3]); g = n - 1; V = n + 1;
    memset(W, -1, sizeof W);
    for (int i = 0; i < B; i++) for (int t = 0; t < T; t++) W[R(i, t)][R(i, t)] = -2;
    norb = 0;
    for (int i = 0; i < B; i++) for (int j = 0; j < B; j++) for (int s = 0; s < T; s++) {
        if (i == j && s == 0) continue;
        orb_i[norb] = i; orb_j[norb] = j; orb_s[norb] = s; orbfree[norb] = true; norb++;
    }
    for (int i = 1; i < B; i++) { int o = findo2(i, 0, 0); place_orb(o, 0); orbfree[o] = false; }
    for (int j = 1; j < B; j++) { int o = findo2(0, j, 0); place_orb(o, 0); orbfree[o] = false; }
    { int o = findo2(0, 0, 1); place_orb(o, 0); orbfree[o] = false; }
    firstfree = -1;
    FILE* lf = fopen(argv[4], "r"); const char* m = argv[5]; long long lo = atoll(argv[6]), hi = atoll(argv[7]);
    bool est = !strcmp(m, "est"); int probes = 0; FILE* donef = 0;
    if (est) { probes = atoi(argv[8]); srand(atoi(argv[9])); } else { if (argc > 8) donef = fopen(argv[8], "a"); if (argc > 9) solf = fopen(argv[9], "a"); }
    int nv = (T - 1) + (B - 1) * T; std::vector<int> buf(nv); long long id = 0; double esttot = 0; int estc = 0, conflicts = 0;
    clock_t t0 = clock();
    while (true) {
        bool okread = true; for (int k = 0; k < nv; k++) if (fscanf(lf, "%d", &buf[k]) != 1) { okread = false; break; }
        if (!okread) break;
        long long me = id++; if (me < lo || me >= hi) continue;
        int base = sp; std::vector<int> placed; bool ok = true;
        for (int s = 2; s < T && ok; s++) { int o = findo2(0, 0, s); if (!place_orb(o, buf[s - 1])) ok = false; else { orbfree[o] = false; placed.push_back(o); } }
        for (int j = 1; j < B && ok; j++) for (int s = 1; s < T && ok; s++) { int o = findo2(0, j, s); if (!place_orb(o, buf[T - 1 + (j - 1) * T + s])) ok = false; else { orbfree[o] = false; placed.push_back(o); } }
        if (!ok) { conflicts++; if (donef) { fprintf(donef, "leaf %lld conflict nodes 0 sols 0\n", me); fflush(donef); } }
        else if (est) { double t = 0; for (int p = 0; p < probes; p++) { est_sum = 0; prodw = 1; rec_est(); t += est_sum; } esttot += t / probes; estc++;
            printf("leaf %lld est %.3e\n", me, t / probes); fflush(stdout); }
        else { long long n0 = nodes, s0 = sols; rec(); if (donef) { fprintf(donef, "leaf %lld nodes %lld sols %lld\n", me, nodes - n0, sols - s0); fflush(donef); } }
        for (int o : placed) orbfree[o] = true; unplace_orb(base);
    }
    double tm = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("n=%d B=%d T=%d leaves read %lld range [%lld,%lld) conflicts %d %s sols=%lld nodes=%lld est_mean=%.3e time=%.1fs\n", n, B, T, id, lo, hi, conflicts, est ? "EST" : "RUN", sols, nodes, estc ? esttot / estc : 0.0, tm);
}
