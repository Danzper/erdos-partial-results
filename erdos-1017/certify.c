/* Erdős problem 1017: separate check of the upper bounds for n = 10 (n = 11 with -DN=11). Uses no cp table and none of the
   recursion in extend.c.

   For every graph with k > n^2/4 edges it SEARCHES for a partition into at most f(n,k) cliques (greedy, then randomised greedy,
   then backtracking) and CHECKS it from scratch: every part is a clique, no edge repeated, all edges covered. How it was
   found does not matter.

   Graphs: every class on n - 1 vertices with enough edges, plus a vertex of minimum degree. That none is missing shows in the
   weights, which must add up to L C(n(n-1)/2, k), with L = 2520 (n = 10) or 27720 (n = 11, modulo 2^64).

   Usage: certify CLASSES TABLE K PARTS     (CLASSES9 as text for N = 10, CLASSES10 binary for N = 11) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned long long u64;
#ifndef N
#define N 10
#endif
enum { KMAX = N * (N - 1) / 2, LCM = N == 10 ? 2520 : 27720, FACT = N == 10 ? 362880 : 3628800 };
static uint64_t rng = 88172645463325252ull;
static unsigned rnd(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng >> 20; }
static int sol[KMAX + 1];                                       /* vertex sets */

static int check(const int *g, int n, int k, int limit) {
    int seen[N][N] = {{0}}, sum = 0;
    if (n > limit) return 0;
    for (int t = 0; t < n; t++) for (int a = 0; a < N; a++) for (int b = a + 1; b < N; b++) if (sol[t] >> a & 1 && sol[t] >> b & 1) {
        if (!(g[a] >> b & 1) || !(g[b] >> a & 1) || seen[a][b]++) return 0;
        sum++;
    }
    return sum == k;
}
static void remove_clique(int *h, int s) { for (int x = s; x; x &= x - 1) { int v = __builtin_ctz(x); h[v] &= ~s; } }
static int size, which;                                    /* a largest clique of h, ties broken at random */
static void largest(const int *h, int c, int cand, int t) {
    if (t + __builtin_popcount(cand) < size) return;
    if (!cand) { static int ties; if (t > size) { size = t; which = c; ties = 1; } else if (rnd() % ++ties == 0) which = c; return; }
    for (int x = cand; x; x &= x - 1) { int v = __builtin_ctz(x); largest(h, c | 1 << v, cand & h[v] & -(2 << v), t + 1); }
}
static int greedy(const int *g, int k, int limit, int noise) {
    int h[N], n = 0; memcpy(h, g, sizeof h);
    while (k > 0) {
        if (n == limit) return 0;
        size = 1; which = 0;
        if (noise && rnd() % 4 == 0) {                   /* sometimes: a largest one through a random vertex */
            int v = rnd() % N; if (!h[v]) continue;
            largest(h, 1 << v, h[v], 1);
        } else largest(h, 0, (1 << N) - 1, 0);
        sol[n++] = which; int t = __builtin_popcount(which); k -= t * (t - 1) / 2; remove_clique(h, which);
    }
    return n;
}
static long steps;
static int backtrack(int *h, int k, int n, int limit) {        /* branches on the edge with fewest common neighbours */
    if (!k) return n;
    if (n >= limit || ++steps > 20000000) return 0;
    int a = -1, b = -1, fewest = 99;
    for (int v = 0; v < N; v++) for (int x = h[v] & -(2 << v); x; x &= x - 1) {
        int w = __builtin_ctz(x), c = __builtin_popcount(h[v] & h[w]); if (c < fewest) fewest = c, a = v, b = w; }
    int com = h[a] & h[b];
    for (int t = fewest; t >= 0; t--) for (int s = com;; s = (s - 1) & com) {
        if (__builtin_popcount(s) == t) {
            int ok = 1; for (int x = s; x && ok; x &= x - 1) { int v = __builtin_ctz(x); ok = !((s & ~(1 << v)) & ~h[v]); }
            if (ok) { int g[N], q = s | 1 << a | 1 << b, r; memcpy(g, h, sizeof g); remove_clique(g, q); sol[n] = q;
                if ((r = backtrack(g, k - (t + 2) * (t + 1) / 2, n + 1, limit))) return r; }
        }
        if (!s) break;
    }
    return 0;
}
int main(int argc, char **argv) {
    if (argc != 5) return 2;
    int f[KMAX + 1] = {0}, K = atoi(argv[3]), PARTS = atoi(argv[4]), i = 0, v; char l[300];
    u64 e, au, total[KMAX + 1] = {0}, cases = 0, how[3] = {0}, missing = 0;
    FILE *h = fopen(argv[2], "r"); if (!h) return 1;
    while (fgets(l, sizeof l, h)) { int m, k, x; if (sscanf(l, "n=%d k=%d f=%d", &m, &k, &x) == 3 && m == N && k >= 0 && k <= KMAX) f[k] = x; }
    fclose(h); h = fopen(argv[1], N == 10 ? "r" : "rb"); if (!h) return 1;
    for (;; i++) {
        if (N == 10) { if (fscanf(h, "%llu %llu %d", &e, &au, &v) != 3) break; }
        else { u64 t[2]; if (fread(t, 16, 1, h) != 1) break; e = t[0]; au = t[1]; }
        int ne = __builtin_popcountll(e), g[N] = {0}, b = 0;
        if (N == 10 && ne <= 20) continue;
        if (i % PARTS != K) continue;
        for (int j = 1; j < N - 1; j++) for (int a = 0; a < j; a++, b++) if (e >> b & 1) g[a] |= 1 << j, g[j] |= 1 << a;
        for (int r = 0; r < 1 << (N - 1); r++) {
            int G[N], d = __builtin_popcount(r), k = ne + d, m = 1, a, n;
            if (k <= N * N / 4) continue;
            for (a = 0; a < N - 1; a++) { G[a] = g[a] | (r >> a & 1) << (N - 1); int y = __builtin_popcount(G[a]); if (y < d) break; m += y == d; }
            if (a < N - 1) continue;
            G[N - 1] = r; cases++; total[k] += FACT / au * (N * LCM / m);
            n = greedy(G, k, f[k], 0); int c = 0;
            for (int t = 0; !n && t < 300; t++) n = greedy(G, k, f[k], 1), c = 1;
            if (!n) { int H[N]; memcpy(H, G, sizeof H); steps = 0; n = backtrack(H, k, 0, f[k]); c = 2; }
            if (n && check(G, n, k, f[k])) how[c]++;
            else { missing++; printf("NO PARTITION k=%d class=%llu last=%d\n", k, e, r); }
        }
    }
    for (int k = N * N / 4 + 1; k <= KMAX; k++) printf("k=%d f=%d weight=%llu\n", k, f[k], total[k]);
    printf("part %d of %d: %llu graphs, without partition %llu; greedy %llu, randomised greedy %llu, backtracking %llu\n", K, PARTS, cases, missing, how[0], how[1], how[2]);
    return missing != 0;
}
