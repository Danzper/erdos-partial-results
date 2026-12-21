/* Erdos problem 65. s(G) = sum of 1/l over the distinct cycle lengths l of G. Conjecture (Erdos, 1981): among the graphs with
   n vertices and at least k(n-k) edges, 2 <= k <= n/2, K_{k,n-k} minimises s, with value B_k = 1/4 + 1/6 + ... + 1/(2k).

   For N vertices and each m from N to N^2/4: the exact minimum of s(G) and the number of isomorphism classes attaining it.
   Upper bound: for the least k with k(N-k) >= m, a subgraph of K_{k,N-k} has s <= B_k. The program builds ALL graphs with
   m edges and s <= B_k, one vertex at a time: deleting a vertex of minimum degree d (d <= 2m/n) does not increase s. For each
   n < N and each number of edges, R_n(m) is the largest s that has to be kept.

   When v is added with neighbourhood r, the new cycles are the paths between two neighbours, plus 2. The path lengths between
   each pair come from a dynamic programme over subsets.

   Check at every level, class by class: the sum of n(n-1)!/|Aut base| over the pairs (base, r) that give G must equal
   (number of minimum degree vertices of G) n!/|Aut G|. The program stops if it does not.

   Usage: extend N [OUTPUT [all|loose]]     (N <= 15; OUTPUT: the minimisers, "m s high_mask low_mask")
   Checking modes: "all" discards nothing (all graphs on N vertices); "loose" discards only above the largest B_k, whatever the
   number of edges, until the last level.
   s is in units of 1/360360 = 1/lcm(1..15). Edge {i,j}, i < j: bit j(j-1)/2 + i. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define U 360360
#define X 16
typedef unsigned long long u64; typedef unsigned __int128 u128;
typedef struct { u128 g; u64 weight, aut; int s; } rec;
static int S_[1 << 16];                                   /* s of each set of lengths (bit l = cycle of length l) */
static int R[X][128], B[128];                             /* B: the B_k of each row */
static u64 fac[X + 1];

/* canonical form: individualise and refine; one of each set of twin vertices in a cell is tried and counts for all */
static int N_, adj[X]; static u128 best; static u64 aut;
static void leaves(int *cell, int nc, u64 weight) {
    for (int changed = 1; changed;) {
        changed = 0;
        for (int i = 0; i < nc && !changed; i++) if (cell[i] & (cell[i] - 1)) for (int j = 0; j < nc && !changed; j++) {
            int by[X + 1] = {0}, g = 0;
            for (int x = cell[i]; x; x &= x - 1) { int v = __builtin_ctz(x); by[__builtin_popcount(adj[v] & cell[j])] |= 1 << v; }
            for (int d = 0; d <= N_; d++) g += by[d] != 0;
            if (g > 1) {
                memmove(cell + i + g, cell + i + 1, (nc - i - 1) * sizeof(int));
                for (int d = 0, p = i; d <= N_; d++) if (by[d]) cell[p++] = by[d];
                nc += g - 1; changed = 1;
            }
        }
    }
    int i = 0; while (i < nc && !(cell[i] & (cell[i] - 1))) i++;
    if (i == nc) {
        int place[X]; u128 f = 0;
        for (int p = 0; p < nc; p++) place[__builtin_ctz(cell[p])] = p;
        for (int v = 0; v < N_; v++) for (int x = adj[v] & ((1 << v) - 1); x; x &= x - 1) {
            int a = place[v], b = place[__builtin_ctz(x)]; if (a < b) { int t = a; a = b; b = t; } f |= (u128)1 << (a * (a - 1) / 2 + b); }
        if (f < best) { best = f; aut = weight; } else if (f == best) aut += weight;
        return;
    }
    for (int left = cell[i]; left;) {
        int v = __builtin_ctz(left), twins = 0, b[X + 1];
        for (int x = left; x; x &= x - 1) { int w = __builtin_ctz(x); if ((adj[v] & ~(1 << w)) == (adj[w] & ~(1 << v))) twins |= 1 << w; }
        left &= ~twins;
        memcpy(b, cell, i * sizeof(int)); b[i] = 1 << v; b[i + 1] = cell[i] & ~(1 << v);
        memcpy(b + i + 2, cell + i + 1, (nc - i - 1) * sizeof(int));
        leaves(b, nc + 1, weight * __builtin_popcount(twins));
    }
}
static void canonical(int n) { N_ = n; int c[X + 1] = {(1 << n) - 1}; best = ~(u128)0; aut = 0; leaves(c, 1, 1); }

static int cmp(const void *a, const void *b) { const rec *x = a, *y = b; return x->g < y->g ? -1 : x->g > y->g; }
static rec *out; static size_t ns, cap;
static int g_[X], paths[X][X], n0, m0, deg[X]; static u64 weight0;

static int base_cycles(void) {                            /* paths[a][b]: path lengths; returns the cycle lengths of the base */
    static unsigned short ends[1 << 15]; int c = 0; memset(paths, 0, sizeof paths);
    for (int a = 0; a < n0; a++) {
        for (int s = 0; s < 1 << n0; s++) ends[s] = 0;
        ends[1 << a] = 1 << a;
        for (int s = 1 << a; s < 1 << n0; s++) if (ends[s]) {
            int l = __builtin_popcount(s) - 1;
            for (int x = ends[s]; x; x &= x - 1) { int v = __builtin_ctz(x); paths[a][v] |= 1 << l;
                for (int y = g_[v] & ~s; y; y &= y - 1) { int w = y & -y; ends[s | w] |= w; } }
            if (l >= 2 && ends[s] & g_[a]) c |= 1 << (l + 1);
        }
    }
    return c;
}
static void extend(int from, int r, int c) {
    int d = __builtin_popcount(r), m = m0 + d;
    if (S_[c] <= R[n0 + 1][m]) {                          /* does the new vertex have minimum degree? */
        int ok = 1; for (int a = 0; a < n0 && ok; a++) ok = deg[a] + (r >> a & 1) >= d;
        if (ok) {
            for (int a = 0; a < n0; a++) adj[a] = g_[a] | (r >> a & 1) << n0;
            adj[n0] = r; canonical(n0 + 1);
            if (ns == cap) { cap = cap ? cap * 2 : 1 << 16; out = realloc(out, cap * sizeof(rec)); if (!out) { puts("out of memory"); exit(1); } }
            out[ns++] = (rec){best, weight0, aut, S_[c]};
        }
    }
    int limit = 0; for (int e = m + 1; e <= m0 + n0; e++) if (R[n0 + 1][e] > limit) limit = R[n0 + 1][e];
    for (int v = from; v < n0; v++) {
        int c2 = c; for (int x = r; x; x &= x - 1) c2 |= paths[v][__builtin_ctz(x)] << 2;
        if (S_[c2] <= limit) extend(v + 1, r | 1 << v, c2);
    }
}
int main(int argc, char **argv) {
    int N = argc > 1 ? atoi(argv[1]) : 0; if (N < 4 || N > 15) return 2;
    fac[0] = 1; for (int i = 1; i <= X; i++) fac[i] = fac[i - 1] * i;
    for (int c = 0; c < 1 << 16; c++) for (int l = 3; l < 16; l++) if (c >> l & 1) S_[c] += U / l;
    memset(R, -1, sizeof R);
    for (int m = N; m <= N * N / 4; m++) { int k = 1, b = 0; while (k * (N - k) < m) k++, b += U / (2 * k); R[N][m] = B[m] = b; }
    for (int n = N; n > 1; n--) for (int m = 0; m <= n * (n - 1) / 2; m++) for (int d = 0; d <= 2 * m / n && d < n; d++)
        if (R[n][m] > R[n - 1][m - d]) R[n - 1][m - d] = R[n][m];
    if (argc > 3) for (int n = 0; n <= N; n++) for (int m = 0; m <= n * (n - 1) / 2; m++) {
        if (!strcmp(argv[3], "all")) R[n][m] = 1 << 28; else if (n < N) R[n][m] = R[N][N * N / 4]; }
    rec *b = calloc(1, sizeof(rec)); size_t nb = 1; b->aut = 1; clock_t t0 = clock();
    for (int n = 2; n <= N; n++) {
        ns = cap = 0; out = NULL; n0 = n - 1;
        for (size_t i = 0; i < nb; i++) {
            m0 = 0; weight0 = n * (fac[n - 1] / b[i].aut); memset(g_, 0, sizeof g_);
            for (int j = 1, t = 0; j < n0; j++) for (int a = 0; a < j; a++, t++) if (b[i].g >> t & 1) g_[a] |= 1 << j, g_[j] |= 1 << a, m0++;
            for (int a = 0; a < n0; a++) deg[a] = __builtin_popcount(g_[a]);
            int c = base_cycles(); if (S_[c] != b[i].s) { puts("CYCLE MISMATCH"); return 1; }
            extend(0, 0, c);
        }
        free(b); b = out; qsort(b, ns, sizeof(rec), cmp); size_t pairs = ns; nb = 0;
        for (size_t i = 0, j; i < ns; i = j) {
            rec x = b[i]; u64 w = 0; for (j = i; j < ns && b[j].g == x.g; j++) { w += b[j].weight; if (b[j].s != x.s || b[j].aut != x.aut) { puts("MISMATCH"); return 1; } }
            int q[X] = {0}, dm = X, cnt = 0;
            for (int p = 1, t = 0; p < n; p++) for (int a = 0; a < p; a++, t++) if (x.g >> t & 1) q[a]++, q[p]++;
            for (int a = 0; a < n; a++) if (q[a] < dm) dm = q[a], cnt = 1; else cnt += q[a] == dm;
            if (w != cnt * (fac[n] / x.aut)) { printf("COUNT MISMATCH n=%d\n", n); return 1; }
            b[nb++] = x;
        }
        fprintf(stderr, "n=%d: %zu extensions, %zu classes, %.1f s\n", n, pairs, nb, (double)(clock() - t0) / CLOCKS_PER_SEC);
    }
    int s[128]; u64 cnt[128] = {0}, tot[128] = {0}; for (int m = 0; m < 128; m++) s[m] = 1 << 30;
    #define EDGES(g) (__builtin_popcountll((u64)(g)) + __builtin_popcountll((u64)((g) >> 64)))
    for (size_t i = 0; i < nb; i++) { int m = EDGES(b[i].g); tot[m]++; if (b[i].s < s[m]) s[m] = b[i].s, cnt[m] = 1; else cnt[m] += b[i].s == s[m]; }
    for (int m = N; m <= N * N / 4; m++) {
        int k = 0; for (int x = 2; x <= N / 2; x++) if (x * (N - x) == m) k = x;
        printf("n=%d m=%d min=%d classes=%llu B=%d built=%llu%s", N, m, s[m], cnt[m], B[m], tot[m], s[m] < B[m] ? " BELOW" : "");
        if (k) printf("   <- K_{%d,%d}: %s", k, N - k, s[m] == B[m] ? cnt[m] == 1 ? "unique minimum" : "minimum, not unique" : "REFUTED");
        puts("");
    }
    if (argc > 2) { FILE *h = fopen(argv[2], "w"); if (!h) return 1;
        for (size_t i = 0; i < nb; i++) { int m = EDGES(b[i].g); if (b[i].s == s[m]) fprintf(h, "%d %d %llu %llu\n", m, b[i].s, (u64)(b[i].g >> 64), (u64)b[i].g); } fclose(h); }
    return 0;
}
