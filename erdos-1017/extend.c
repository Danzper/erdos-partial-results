/* Erdős problem 1017: f(n,k) for n = 9, 10, 11, from the table cp of all labelled graphs on 8 vertices.

   If v has neighbourhood N in G, the cliques of a partition through v split N into cliques C1..Cr of G - v, so
   cp(G) = min r + cp(G - v minus the edges inside the Ci).
   Pruning: deleting the edges of one clique lowers cp by at most 1, so "used + cp(what is left)" never decreases;
   and cp(H) >= cp(H - w).

   Only k > n^2/4 is computed for n = 10, 11, removing a vertex of minimum degree d <= 2k/n: this leaves at least 21 edges on 9
   vertices, or 26 on 10.

   Usage:  extend table T8                          the cp table for n = 8 (256 MB)
           extend nine T8 CLASSES9 CLASSES8         table for n = 9, and all classes on 9 and 8 vertices: "mask |Aut| cp"
           extend ten T8 CLASSES9 K PARTS           part K of PARTS of n = 10
           extend ten T8 CLASSES9 K PARTS all       same, without the minimum-degree restriction
           extend classes10 CLASSES9 OUT K PARTS    classes on 10 vertices with k > 25 (binary: mask, |Aut|)
           extend merge CLASSES10 PART...           merges the parts of classes10
           extend eleven T8 CLASSES10 K PARTS       part K of PARTS of n = 11
   Edge {i,j}, i < j, is bit j(j-1)/2 + i. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef unsigned long long u64; typedef uint32_t u32;
#define A(i, j) ((i) < (j) ? (j) * ((j) - 1) / 2 + (i) : (i) * ((i) - 1) / 2 + (j))
static uint8_t *cp8; static u64 inside[1024];           /* edges inside each vertex set */
static const u64 M28 = (1ull << 28) - 1;

static void fill_table(void) {
    static u32 list[28][64]; int c[28] = {0};
    for (int s = 1; s < 256; s++) if (s & (s - 1)) { int a = 63 - __builtin_clzll(inside[s]); list[a][c[a]++] = inside[s]; }
    cp8[0] = 0;
    for (u32 e = 1; e < 1u << 28; e++) {
        int a = 31 - __builtin_clz(e), best = 255;
        for (int t = 0; t < c[a]; t++) { u32 q = list[a][t]; if ((e & q) == q && cp8[e ^ q] < best) best = cp8[e ^ q]; }
        cp8[e] = best + 1;
    }
}
/* Is there a partition of (e on 8 vertices plus a vertex with neighbourhood r) with used + ... < limit? */
static int below9(u64 e, int r, int used, int limit) {
    if (used + cp8[e] + (r != 0) >= limit && (r == 0 || used + cp8[e] >= limit)) return 0;
    if (!r) return 1;
    int v = r & -r, rest = r ^ v;
    for (int s = rest;; s = (s - 1) & rest) {
        u64 q = inside[s | v];
        if ((e & q) == q && below9(e ^ q, rest ^ s, used + 1, limit)) return 1;
        if (!s) return 0;
    }
}
static int cp9(u64 e, int r) { int t = 1; while (!below9(e, r, 0, t)) t++; return t - 1; }
/* Same for e on 9 vertices (36 bits) plus a tenth vertex with neighbourhood r. */
static int below10(u64 e, int r, int used, int limit) {
    if (used + cp8[e & M28] >= limit) return 0;
    if (!r) return below9(e & M28, e >> 28, used, limit);
    int v = r & -r, rest = r ^ v;
    for (int s = rest;; s = (s - 1) & rest) {
        u64 q = inside[s | v];
        if ((e & q) == q && below10(e ^ q, rest ^ s, used + 1, limit)) return 1;
        if (!s) return 0;
    }
}
/* Same for e on 10 vertices (45 bits) plus an eleventh vertex. */
static int below11(u64 e, int r, int used, int limit) {
    if (used + cp8[e & M28] >= limit) return 0;
    if (!r) return below10(e & ((1ull << 36) - 1), e >> 36, used, limit);
    int v = r & -r, rest = r ^ v;
    for (int s = rest;; s = (s - 1) & rest) {
        u64 q = inside[s | v];
        if ((e & q) == q && below11(e ^ q, rest ^ s, used + 1, limit)) return 1;
        if (!s) return 0;
    }
}
/* Canonical form: individualise and refine. Of the twin vertices in a cell one is tried and counted for all. */
static int N_; static int adj[10]; static u64 best_form, aut;
static void leaves(int *cell, int nc, u64 weight) {
    for (int changed = 1; changed;) {
        changed = 0;
        for (int i = 0; i < nc && !changed; i++) for (int j = 0; j < nc && !changed; j++) {
            int by[11] = {0}, g = 0;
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
        int pos[10]; u64 f = 0;
        for (int p = 0; p < nc; p++) pos[__builtin_ctz(cell[p])] = p;
        for (int v = 0; v < N_; v++) for (int x = adj[v] & ((1 << v) - 1); x; x &= x - 1) f |= 1ull << A(pos[v], pos[__builtin_ctz(x)]);
        if (f < best_form) { best_form = f; aut = weight; } else if (f == best_form) aut += weight;
        return;
    }
    for (int left = cell[i]; left;) {
        int v = __builtin_ctz(left), twins = 0, b[10];
        for (int x = left; x; x &= x - 1) { int w = __builtin_ctz(x); if ((adj[v] & ~(1 << w)) == (adj[w] & ~(1 << v))) twins |= 1 << w; }
        left &= ~twins;
        memcpy(b, cell, i * sizeof(int)); b[i] = 1 << v; b[i + 1] = cell[i] & ~(1 << v);
        memcpy(b + i + 2, cell + i + 1, (nc - i - 1) * sizeof(int));
        leaves(b, nc + 1, weight * __builtin_popcount(twins));
    }
}
static u64 canonical(int n, u64 e) {
    N_ = n; for (int i = 0; i < n; i++) adj[i] = 0;
    for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) if (e >> A(i, j) & 1) { adj[i] |= 1 << j; adj[j] |= 1 << i; }
    int c[10] = {(1 << n) - 1}; best_form = ~0ull; aut = 0; leaves(c, 1, 1); return best_form;
}
static int cmp(const void *a, const void *b) { u64 x = *(u64 *)a, y = *(u64 *)b; return (x > y) - (x < y); }
static u64 *extend(int n, u64 *base, int nb, int *nn) {       /* classes on n vertices from those on n - 1 */
    u64 *t = malloc(((size_t)nb << (n - 1)) * 8); size_t m = 0, u = 0;
    for (int i = 0; i < nb; i++) for (u64 r = 0; r < 1ull << (n - 1); r++) t[m++] = canonical(n, base[i] | r << ((n - 1) * (n - 2) / 2));
    qsort(t, m, 8, cmp);
    for (size_t i = 0; i < m; i++) if (!i || t[i] != t[i - 1]) t[u++] = t[i];
    *nn = u; return t;
}
/* Moves a vertex of least degree to the last place; g receives the degrees. */
static u64 min_last(u64 e, int n, int *g) {
    int w = 0; u64 x = 0; for (int a = 0; a < n; a++) g[a] = 0;
    for (int b = 1; b < n; b++) for (int a = 0; a < b; a++) if (e >> A(a, b) & 1) g[a]++, g[b]++;
    for (int a = 1; a < n; a++) if (g[a] < g[w]) w = a;
    for (int b = 1; b < n; b++) for (int a = 0; a < b; a++) if (e >> A(a, b) & 1) {
        int p = a == w ? n - 1 : a == n - 1 ? w : a, q = b == w ? n - 1 : b == n - 1 ? w : b; x |= 1ull << A(p, q); }
    int t = g[w]; g[w] = g[n - 1]; g[n - 1] = t; return x;
}
/* If the new vertex with neighbourhood r has minimum degree: how many vertices have it. Otherwise 0. */
static int min_count(const int *g, int n, int r) {
    int d = __builtin_popcount(r), m = 1;
    for (int a = 0; a < n; a++) { int y = g[a] + (r >> a & 1); if (y < d) return 0; m += y == d; }
    return m;
}
static void load(void *p, size_t t, const char *f) { FILE *h = fopen(f, "rb"); if (!h || fread(p, 1, t, h) != t) { perror(f); exit(1); } fclose(h); }

int main(int argc, char **argv) {
    if (argc < 3) return 2;
    for (int s = 0; s < 1024; s++) for (int j = 1; j < 10; j++) for (int i = 0; i < j; i++) if (s >> i & 1 && s >> j & 1) inside[s] |= 1ull << A(i, j);
    if (!strcmp(argv[1], "classes10") && argc == 6) {
        int K = atoi(argv[4]), PARTS = atoi(argv[5]), v, g[10]; u64 e, au, (*t)[2] = malloc(16u * 6000000), m = 0, u = 0;
        FILE *h = fopen(argv[2], "r"); if (!h || !t) return 1;
        for (int i = 0; fscanf(h, "%llu %llu %d", &e, &au, &v) == 3; i++) {
            if (i % PARTS != K || __builtin_popcountll(e) < 21) continue;
            u64 x = min_last(e, 9, g);
            for (u64 r = 0; r < 512; r++) if (__builtin_popcountll(e) + __builtin_popcountll(r) > 25 && min_count(g, 9, r)) {
                if (m == 6000000) return 1;
                t[m][0] = canonical(10, x | r << 36); t[m++][1] = aut; }
        }
        fclose(h); qsort(t, m, 16, cmp);
        for (u64 i = 0; i < m; i++) if (!i || t[i][0] != t[i - 1][0]) { u64 a = t[i][0], b = t[i][1]; t[u][0] = a; t[u++][1] = b; }
        h = fopen(argv[3], "wb"); if (!h || fwrite(t, 16, u, h) != u) return 1; fclose(h);
        printf("part %d of %d: %llu graphs, %llu classes\n", K, PARTS, m, u); return 0;
    }
    if (!strcmp(argv[1], "merge")) {
        u64 (*t)[2] = malloc(16u * 12000000), m = 0, u = 0; if (!t) return 1;
        for (int a = 3; a < argc; a++) { FILE *h = fopen(argv[a], "rb"); if (!h) return 1; m += fread(t + m, 16, 12000000 - m, h); fclose(h); }
        if (m == 12000000) return 1;
        u64 sum[46] = {0}, num[46] = {0}; qsort(t, m, 16, cmp);
        for (u64 i = 0; i < m; i++) if (!i || t[i][0] != t[i - 1][0]) { u64 a = t[i][0], b = t[i][1]; t[u][0] = a; t[u++][1] = b;
            int k = __builtin_popcountll(a); num[k]++; sum[k] += 3628800 / b; }
        FILE *h = fopen(argv[2], "wb"); if (!h || fwrite(t, 16, u, h) != u) return 1; fclose(h);
        for (int k = 26; k < 46; k++) printf("k=%d classes=%llu labelled=%llu\n", k, num[k], sum[k]);
        printf("total %llu\n", u); return 0;
    }
    cp8 = malloc(1 << 28); if (!cp8) return 1;
    if (!strcmp(argv[1], "table")) { fill_table(); FILE *h = fopen(argv[2], "wb"); int ok = h && fwrite(cp8, 1, 1 << 28, h) == 1 << 28; if (h) fclose(h); return !ok; }
    load(cp8, 1 << 28, argv[2]); clock_t t0 = clock();
    int f[46] = {0}; u64 attained[46] = {0}, total[46] = {0}, witness[46] = {0};
    if (!strcmp(argv[1], "nine") && argc == 5) {
        u64 uno[1] = {0}, *c = uno; int nc = 1;
        for (int n = 2; n <= 8; n++) c = extend(n, c, nc, &nc);
        FILE *h8 = fopen(argv[4], "w"); if (!h8) return 1;
        for (int i = 0; i < nc; i++) { canonical(8, c[i]); fprintf(h8, "%llu %llu %d\n", c[i], aut, cp8[c[i]]); }
        fclose(h8);
        printf("classes on 8 vertices: %d\n", nc);
        /* a labelled graph on 9 = a labelled graph on 8 plus the neighbourhood of the last vertex: weight 8!/aut */
        for (int i = 0; i < nc; i++) { canonical(8, c[i]); u64 weight = 40320 / aut;
            for (int r = 0; r < 256; r++) {
                u64 e = c[i] | (u64)r << 28; int k = __builtin_popcountll(e), v = cp9(c[i], r); total[k] += weight;
                if (v > f[k]) { f[k] = v; attained[k] = weight; witness[k] = e; } else if (v == f[k]) attained[k] += weight;
            } }
        for (int k = 0; k <= 36; k++) printf("n=9 k=%d f=%d attained=%llu of=%llu witness=%llu\n", k, f[k], attained[k], total[k], witness[k]);
        printf("table: %.1f s\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
        c = extend(9, c, nc, &nc); FILE *h = fopen(argv[3], "w"); if (!h) return 1;
        for (int i = 0; i < nc; i++) { canonical(9, c[i]); fprintf(h, "%llu %llu %d\n", c[i], aut, cp9(c[i] & M28, c[i] >> 28)); }
        fclose(h); printf("classes on 9 vertices: %d, %.1f s\n", nc, (double)(clock() - t0) / CLOCKS_PER_SEC);
        return 0;
    }
    if (!strcmp(argv[1], "eleven") && argc == 6) {
        int K = atoi(argv[4]), PARTS = atoi(argv[5]), g[10], F[56] = {0}; u64 t[2], x, cases = 0, V[56] = {0}, T[56] = {0}, Q[56] = {0}, R[56] = {0};
        FILE *h = fopen(argv[3], "rb"); if (!h) return 1;
        for (int i = 0; fread(t, 16, 1, h) == 1; i++) {
            if (i % PARTS != K) continue;
            x = min_last(t[0], 10, g); int ne = __builtin_popcountll(x);
            for (int r = 0; r < 1024; r++) {
                int k = ne + __builtin_popcount(r), m; if (k <= 30 || !(m = min_count(g, 10, r))) continue;
                /* 11 * (10!/aut) / m, times 27720; T is modulo 2^64 */
                u64 weight = 3628800 / t[1] * (11 * 27720 / m); cases++; T[k] += weight;
                if (below11(x, r, 0, F[k])) continue;
                int c = F[k]; while (!below11(x, r, 0, c + 1)) c++;
                if (c > F[k]) { F[k] = c; V[k] = 0; Q[k] = x; R[k] = r; }
                V[k] += weight;
            }
        }
        for (int k = 31; k <= 55; k++) printf("n=11 k=%d f=%d attained27720=%llu of27720=%llu witness=%llu last=%llu\n", k, F[k], V[k], T[k], Q[k], R[k]);
        printf("part %d of %d: %llu cases, %.1f s\n", K, PARTS, cases, (double)(clock() - t0) / CLOCKS_PER_SEC);
        return 0;
    }
    if (strcmp(argv[1], "ten") || argc < 6) return 2;
    int all = argc > 6;
    int K = atoi(argv[4]), PARTS = atoi(argv[5]), i = 0, v; u64 e, au, cases = 0; FILE *h = fopen(argv[3], "r"); if (!h) return 1;
    for (; fscanf(h, "%llu %llu %d", &e, &au, &v) == 3; i++) {
        if (i % PARTS != K) continue;
        int g[9] = {0}, ne = __builtin_popcountll(e), w = 0; u64 x = 0;
        for (int b = 1; b < 9; b++) for (int a = 0; a < b; a++) if (e >> A(a, b) & 1) g[a]++, g[b]++;
        for (int a = 1; a < 9; a++) if (g[a] < g[w]) w = a;     /* least degree last */
        for (int b = 1; b < 9; b++) for (int a = 0; a < b; a++) if (e >> A(a, b) & 1) {
            int p = a == w ? 8 : a == 8 ? w : a, q = b == w ? 8 : b == 8 ? w : b; x |= 1ull << A(p, q); }
        int gg = g[w]; g[w] = g[8]; g[8] = gg;
        for (int r = 0; r < 512; r++) {                         /* only if the tenth vertex has minimum degree */
            int d = __builtin_popcount(r), k = ne + d, m = 1, a = 0; if (k <= 25) continue;
            for (; a < 9; a++) { int y = g[a] + (r >> a & 1); if (all) continue; if (y < d) break; m += y == d; }
            if (a < 9) continue;
            /* a labelled graph appears once per vertex of minimum degree: 10 * (9!/aut) / m, times 2520 */
            u64 weight = all ? 362880 / au * 2520 : 362880 / au * 25200 / m; cases++; total[k] += weight;
            if (below10(x, r, 0, f[k])) continue;
            int t = f[k]; while (!below10(x, r, 0, t + 1)) t++;
            if (t > f[k]) { f[k] = t; attained[k] = 0; witness[k] = x | (u64)r << 36; }
            attained[k] += weight;
        }
    }
    for (int k = 26; k <= 45; k++) printf("n=10 k=%d f=%d attained2520=%llu of2520=%llu witness=%llu\n", k, f[k], attained[k], total[k], witness[k]);
    printf("part %d of %d: %llu cases, %.1f s\n", K, PARTS, cases, (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
