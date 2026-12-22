// Starters of Z_g (g odd): partitions of Z_g \ {0} into pairs whose
// differences +-(a-b) cover Z_g \ {0}. Lists one representative (lexicographically smallest) per orbit of the
// multipliers Z_g^*, and checks by orbit counting that the orbits of the representatives contain all starters.
// usage: starters n > starters<n>.txt      (g = n-1; one starter per line, pairs a<b in order of a)
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <numeric>
#include "idle.h"
static int g, m; static int par[64], inve[64]; static std::vector<int> mult; static std::vector<std::vector<int>> reps;
static long long total = 0, covered = 0;
static void leaf() {
    total++;
    int stab = 0;
    for (int l : mult) {                       // compare l*S with S as partner sequences
        int inv = inve[l];
        int c = 0;
        for (int x = 1; x < g; x++) { int y = par[x * inv % g] * l % g; if (y != par[x]) { c = y < par[x] ? -1 : 1; break; } }
        if (c < 0) return;                     // a smaller image exists: not the representative
        if (c == 0) stab++;
    }
    covered += (long long)mult.size() / stab;
    std::vector<int> r; for (int x = 1; x < g; x++) if (par[x] > x) { r.push_back(x); r.push_back(par[x]); }
    reps.push_back(r);
}
static void rec(unsigned used, unsigned dif) {
    int a = __builtin_ctz(~used); if (a >= g) { leaf(); return; }
    for (int b = a + 1; b < g; b++) if (!(used >> b & 1)) {
        int d = std::min(b - a, g - b + a); if (dif >> d & 1) continue;
        par[a] = b; par[b] = a; rec(used | 1u << a | 1u << b, dif | 1u << d);
    }
}
int main(int argc, char** argv) {
    go_idle(); g = atoi(argv[1]) - 1; m = (g - 1) / 2;
    for (int l = 1; l < g; l++) if (std::gcd(l, g) == 1) { mult.push_back(l); int i = 1; while (i * l % g != 1) i++; inve[l] = i; }
    rec(1, 1); std::sort(reps.begin(), reps.end());
    for (auto& r : reps) { for (int x : r) printf("%d ", x); printf("\n"); }
    fprintf(stderr, "g=%d starters %lld representatives %zu covered %lld %s\n", g, total, reps.size(), covered, covered == total ? "OK" : "MISMATCH");
    return covered == total ? 0 : 1;
}
