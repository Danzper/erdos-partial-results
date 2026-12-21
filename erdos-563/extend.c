/* Erdős problem 563. Set Ramsey numbers (Bolze and Harborth, 1981):
   R(s,m; t,n) = least p such that every graph on p vertices has s vertices spanning >= m edges or t vertices spanning >= n non-edges.
   For problem 563, F(p,a) = least k with R(k,C-e; k,C-e) > p, where C = k(k-1)/2 and e = floor(a*C).

   Builds ALL "good" graphs (with neither of the two) on p = 1, 2, 3, ... vertices, one per isomorphism class, adding one vertex at a
   time: deleting a vertex of a good graph leaves a good graph. The first p with none is R.

   Check at every level, for every class: a labelled graph on p vertices arises exactly once from a labelled base and a neighbourhood,
   so adding (p-1)!/|Aut base| over the pairs (base, neighbourhood) that give G must yield p!/|Aut G|. The program stops otherwise.

   If s = t and m = n, swapping the colours keeps graphs good: one of each pair (graph, complement) is stored, and the group is that of
   permutations and colour swaps (2*p! elements). Printed counts are always of ordinary isomorphism classes. A minus sign before s
   switches this off (for checking).

   Usage: extend s m t n [THREADS [MAX_STORED [OUTPUT]]]     (up to 20 vertices; about 100 bytes of memory per stored graph)
   OUTPUT: the stored good graphs of the last non-empty level, "p matrix": edge {i,j}, i < j, is character j(j-1)/2 + i. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdatomic.h>
#include <pthread.h>
#include <time.h>
#define X 21
#define W 3                                               /* 64-bit words per graph: 190 pairs for 20 vertices */
#define PARTS 4096
typedef unsigned long long u64; 
typedef struct { u64 g[W], aut, w; } reg;                 /* w: sum of weights; aut: symmetries (0: empty slot; bit 63: self-complementary) */
#define AC (1ull << 63)
#define TL static _Thread_local

/* ---- canonical form: individualise and refine; of the twin vertices in a cell, one is tried and counts for all ---- */
TL int N_, adj[X]; TL u64 best[W], aut;
static void leaves(int *cell, int nc, u64 weight) {
    for (int changed = 1; changed;) {
        changed = 0;
        for (int i = 0; i < nc && !changed; i++) if (cell[i] & (cell[i] - 1)) for (int j = 0; j < nc && !changed; j++) {
            int por[X + 1] = {0}, g = 0;
            for (int x = cell[i]; x; x &= x - 1) { int v = __builtin_ctz(x); por[__builtin_popcount(adj[v] & cell[j])] |= 1 << v; }
            for (int d = 0; d <= N_; d++) g += por[d] != 0;
            if (g > 1) {
                memmove(cell + i + g, cell + i + 1, (nc - i - 1) * sizeof(int));
                for (int d = 0, p = i; d <= N_; d++) if (por[d]) cell[p++] = por[d];
                nc += g - 1; changed = 1;
            }
        }
    }
    int i = 0; while (i < nc && !(cell[i] & (cell[i] - 1))) i++;
    if (i == nc) {
        int pos[X]; u64 f[W] = {0};
        for (int p = 0; p < nc; p++) pos[__builtin_ctz(cell[p])] = p;
        for (int v = 0; v < N_; v++) for (int x = adj[v] & ((1 << v) - 1); x; x &= x - 1) {
            int a = pos[v], b = pos[__builtin_ctz(x)]; if (a < b) { int t = a; a = b; b = t; } b += a * (a - 1) / 2; f[b >> 6] |= 1ull << (b & 63); }
        int c = 0; for (int q = W - 1; q >= 0 && !c; q--) c = f[q] < best[q] ? -1 : f[q] > best[q];
        if (c < 0) { memcpy(best, f, sizeof f); aut = weight; } else if (!c) aut += weight;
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

/* ---- table of classes, split into locked parts ---- */
static struct { pthread_mutex_t c; reg *t; size_t cap, n; } T[PARTS];
static atomic_size_t classes, next; static size_t maxc; static atomic_int bad, full;
static void put(reg *t, size_t cap, reg *x, size_t *n, u64 h) {
    size_t i = h & (cap - 1);
    for (; t[i].aut; i = (i + 1) & (cap - 1)) if (!memcmp(t[i].g, x->g, sizeof x->g)) {
        if (t[i].aut != x->aut) bad = 1;
        t[i].w += x->w; return; }
    t[i] = *x; ++*n;
}
static u64 mix(const u64 *g) { u64 h = 0; for (int q = 0; q < W; q++) { h = (h ^ g[q]) * 0x9E3779B97F4A7C15ull; h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 32; } return h; }
static void store(reg *x) {
    u64 h = mix(x->g); int k = h >> 52; h = h << 12 >> 12;
    pthread_mutex_lock(&T[k].c);
    if (T[k].n * 4 >= T[k].cap * 3) {
        size_t c2 = T[k].cap ? T[k].cap * 2 : 16, z = 0; reg *t = calloc(c2, sizeof(reg)); if (!t) { puts("out of memory"); exit(1); }
        for (size_t i = 0; i < T[k].cap; i++) if (T[k].t[i].aut) put(t, c2, &T[k].t[i], &z, mix(T[k].t[i].g) << 12 >> 12);
        free(T[k].t); T[k].t = t; T[k].cap = c2;
    }
    size_t a = T[k].n; put(T[k].t, T[k].cap, x, &T[k].n, h); a = T[k].n - a;
    pthread_mutex_unlock(&T[k].c);
    if (a && ++classes > maxc) full = 1;
}

/* ---- extension: each set of s-1 (t-1) base vertices allows a maximum (minimum) of neighbours of the new vertex ---- */
static int P[4], sim, n0; static reg *base; static size_t nb; static u64 fac[X + 1];                     /* twice the factorial if sim */
typedef struct { int S, cap_; } cond;
TL int g_[X], first[2][X + 1]; TL cond *L[2]; TL reg fresh;
static void extend(int i, int r) {
    if (i == n0) {
        for (int a = 0; a < n0; a++) adj[a] = g_[a] | (r >> a & 1) << n0;
        adj[n0] = r; N_ = n0 + 1; int all_ = (1 << N_) - 1, e2 = 0, tot = N_ * (N_ - 1), c[X + 1] = {all_}; u64 a1 = 0, f1[W];
        if (sim) { for (int a = 0; a < N_; a++) e2 += __builtin_popcount(adj[a]);
            if (2 * e2 > tot) for (int a = 0; a < N_; a++) adj[a] = all_ & ~adj[a] & ~(1 << a); }    /* the one with fewer edges */
        memset(best, 255, sizeof best); aut = 0; leaves(c, 1, 1);
        if (sim && 2 * e2 == tot) {                        /* tie: the smaller of the two canonical forms */
            memcpy(f1, best, sizeof f1); a1 = aut; for (int a = 0; a < N_; a++) adj[a] = all_ & ~adj[a] & ~(1 << a);
            int d[X + 1] = {all_}; memset(best, 255, sizeof best); aut = 0; leaves(d, 1, 1);
            if (aut != a1) bad = 1;
            if (!memcmp(f1, best, sizeof f1)) aut = aut * 2 | AC;
            else { int m = 0; for (int q = W - 1; q >= 0 && !m; q--) m = f1[q] < best[q] ? -1 : f1[q] > best[q]; if (m < 0) memcpy(best, f1, sizeof f1); }
        }
        memcpy(fresh.g, best, sizeof best); fresh.aut = aut; store(&fresh); return;
    }
    if (full) return;
    for (int v = 0; v < 2; v++) {                          /* v = 1: neighbour. L[0] bounds the neighbours, L[1] the non-neighbours */
        int r2 = r | v << i, ok = 1;
        for (int c = 0; c < 2; c++) for (int j = first[c][i], y = c ? ~r2 : r2; j < first[c][i + 1] && ok; j++) ok = __builtin_popcount(L[c][j].S & y) <= L[c][j].cap_;
        if (ok) extend(i + 1, r2);
    }
}
static void *worker(void *z) {
    (void)z; static const int M = 1 << 20; L[0] = malloc(M * sizeof(cond)); L[1] = malloc(M * sizeof(cond));
    for (size_t i; (i = next++) < nb && !full;) {
        reg *b = base + i; memset(g_, 0, sizeof g_); memset(&fresh, 0, sizeof fresh);
        fresh.w = fac[n0] / (b->aut & ~AC);
        for (int j = 1, t = 0; j < n0; j++) for (int a = 0; a < j; a++, t++) if (b->g[t >> 6] >> (t & 63) & 1) g_[a] |= 1 << j, g_[j] |= 1 << a;
        for (int c = 0; c < 2; c++) {
            int k = P[2 * c] - 1, lim = P[2 * c + 1] - 1, q = 0;
            for (int m = 0; m < n0; m++) {                 /* k-element sets S with largest element m */
                first[c][m] = q; if (m + 1 < k) continue;
                for (int s = (1 << (k - 1)) - 1; s < 1 << m;) {
                    int S = s | 1 << m, e = 0; for (int x = S; x; x &= x - 1) { int v = __builtin_ctz(x); e += __builtin_popcount((c ? ~g_[v] & ~(1 << v) : g_[v]) & S); }
                    int cap_ = lim - e / 2; if (cap_ < k) { if (q == M) { puts("too many conditions"); exit(1); } L[c][q++] = (cond){S, cap_}; }
                    if (!s) break; int l = s & -s, h = s + l; s = ((h ^ s) >> 2) / l | h;
                }
            }
            first[c][n0] = q;
        }
        int ok = 1; for (int c = 0; c < 2; c++) for (int j = 0; j < first[c][n0]; j++) ok &= L[c][j].cap_ >= 0;
        if (ok) extend(0, 0);
    }
    free(L[0]); free(L[1]); return 0;
}
int main(int argc, char **argv) {
    if (argc < 5) return 2; for (int i = 0; i < 4; i++) P[i] = atoi(argv[i + 1]); sim = P[0] == P[2] && P[1] == P[3]; P[0] = abs(P[0]);
    if (P[0] < 2 || P[2] < 2) return 2;
    int threads = argc > 5 ? atoi(argv[5]) : 1; maxc = argc > 6 ? strtoull(argv[6], 0, 10) : 20000000; if (threads > 64) threads = 64;
    fac[0] = 1 + sim; for (int i = 1; i <= 20; i++) fac[i] = fac[i - 1] * i;     /* 2·20! < 2^63 */
    for (int i = 0; i < PARTS; i++) pthread_mutex_init(&T[i].c, 0);
    base = calloc(1, sizeof(reg)); base->aut = sim ? 2 | AC : 1; nb = 1; size_t cl = 1; time_t t0 = time(0); printf("R(%d,%d;%d,%d):", P[0], P[1], P[2], P[3]);
    for (int p = 2; p < X; p++) {
        n0 = p - 1; next = 0; classes = 0; pthread_t h[64];
        for (int i = 0; i < threads; i++) pthread_create(h + i, 0, worker, 0);
        for (int i = 0; i < threads; i++) pthread_join(h[i], 0);
        if (bad) { puts(" DIFFERENT SYMMETRIES"); return 1; }
        if (full) { printf(" > %d (stopped: more than %zu stored with %d vertices), %ld s\n", p, maxc, p, (long)(time(0) - t0)); return 0; }
        if (!classes) {
            printf(" = %d  (%zu classes with %d), %ld s\n", p, cl, p - 1, (long)(time(0) - t0));
            if (argc > 7) { FILE *f = fopen(argv[7], "w"); if (!f) return 1;
                for (size_t i = 0; i < nb; i++) { fprintf(f, "%d ", p - 1); for (int t = 0; t < n0 * (n0 - 1) / 2; t++) fputc('0' + (int)(base[i].g[t >> 6] >> (t & 63) & 1), f); fputc('\n', f); } fclose(f); }
            return 0;
        }
        free(base); base = malloc(classes * sizeof(reg)); if (!base) { puts("out of memory"); return 1; } nb = cl = 0;
        for (int k = 0; k < PARTS; k++) { for (size_t i = 0; i < T[k].cap; i++) if (T[k].t[i].aut) {
                reg x = T[k].t[i]; u64 a = x.aut & ~AC; if (fac[p] % a || x.w != fac[p] / a) { printf(" MISMATCH with %d\n", p); return 1; } base[nb++] = x; cl += sim && !(x.aut & AC) ? 2 : 1; }
            free(T[k].t); T[k].t = 0; T[k].cap = T[k].n = 0; }
        printf(" %d:%zu", p, cl); fflush(stdout);
    }
    printf(" > %d\n", X - 1); return 0;
}
