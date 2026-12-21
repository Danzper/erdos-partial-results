/* Families of triples on n points with no K(2,2,2): all of them up to isomorphism, or the best one-point extensions.
 *
 *   gcc -O3 -march=native -fopenmp -o enumerate enumerate.c          (GCC, 64-bit; uses unsigned __int128)
 *   ./enumerate classes N SIZE DIR            all classes with >= SIZE triples (one file per level in DIR, reused if present)
 *   ./enumerate max     N SIZE DIR [K PARTS]  list the classes on N-1 points, then the largest extension of each one
 *   ./enumerate decide  N SIZE DIR [K PARTS]  same, faster: only decides whether each class extends to >= SIZE triples
 *                                             (K PARTS: only part K, 0 <= K < PARTS, of the last step)
 *
 *   ./enumerate decide 10 74 DIR              NONE: ex_3(10) < 74 (26 min on 8 threads, about 300 MB on disk)
 *   ./enumerate max    10 75 DIR              one minute; prints a family with 73 triples
 *
 * Why it is exhaustive: in a family of m >= SIZE triples on n points some point has degree <= floor(3m/n); deleting it leaves
 * m - floor(3m/n) >= SIZE - floor(3 SIZE/n) triples on n-1 points. Same method as enumerate_extremal.py, written separately.
 * Checks at every listed level: (1) the pairs (labelled family, deleted point) are counted both from the bases and from the
 * classes found, and must agree; (2) no class contains a K(2,2,2); (3) canonical forms are stable. Any failure aborts.
 */
#include <inttypes.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
#define MAXN 10
#define ONE ((u128)1)

static int T[MAXN][MAXN][MAXN], P[MAXN][MAXN];         /* colex indices: adding a point only adds higher bits */
static int ta[120], tb[120], tc[120];
static u64 cycle[MAXN + 1][700];                       /* 4-cycles on m points, as masks of pairs */
static int ncycle[MAXN + 1];
static u128 copy[MAXN + 1][3200];                     /* copies of K(2,2,2) on n points */
static int ncopy[MAXN + 1];

static int c2(int n) { return n * (n - 1) / 2; }
static int c3(int n) { return n * (n - 1) * (n - 2) / 6; }
static int pc(u128 x) { return __builtin_popcountll((u64)x) + __builtin_popcountll((u64)(x >> 64)); }
static int lowest(u128 x) { return (u64)x ? __builtin_ctzll((u64)x) : 64 + __builtin_ctzll((u64)(x >> 64)); }
static void die(const char *s) { fprintf(stderr, "ERROR: %s\n", s); exit(1); }

static void tables(void) {
    for (int c = 0; c < MAXN; c++)
        for (int b = 0; b < c; b++) {
            P[b][c] = P[c][b] = c2(c) + b;
            for (int a = 0; a < b; a++) {
                int i = c3(c) + c2(b) + a;
                T[a][b][c] = T[a][c][b] = T[b][a][c] = T[b][c][a] = T[c][a][b] = T[c][b][a] = i;
                ta[i] = a; tb[i] = b; tc[i] = c;
            }
        }
    for (int n = 4; n <= MAXN; n++)
        for (int a = 0; a < n; a++)
            for (int b = a + 1; b < n; b++)
                for (int c = a + 1; c < n; c++)
                    for (int d = c + 1; d < n; d++) {
                        if (b == c || b == d) continue;
                        cycle[n][ncycle[n]++] = 1ull << P[a][c] | 1ull << P[a][d] | 1ull << P[b][c] | 1ull << P[b][d];
                        for (int e = c + 1; e < n; e++)
                            for (int f = e + 1; f < n; f++) {
                                if (b == e || b == f || d == e || d == f) continue;
                                int p[3][2] = {{a, b}, {c, d}, {e, f}};
                                u128 q = 0;
                                for (int k = 0; k < 8; k++) q |= ONE << T[p[0][k & 1]][p[1][k >> 1 & 1]][p[2][k >> 2]];
                                copy[n][ncopy[n]++] = q;
                            }
                    }
}

/* ---- canonical form: colour refinement plus individualisation. The sum of hashes is invariant; if two sums collided by
 *      chance the refinement would only be coarser, and the result would still be correct ---- */
typedef struct { int n, m, x[120], y[120], z[120]; u128 best; int any; u64 autos; } Canon;

static u64 mix(u64 x) {
    x += 0x9e3779b97f4a7c15ull; x = (x ^ x >> 30) * 0xbf58476d1ce4e5b9ull; x = (x ^ x >> 27) * 0x94d049bb133111ebull;
    return x ^ x >> 31;
}
static u64 pair_hash(int a, int b) { return a < b ? mix((u64)a << 8 | b) : mix((u64)b << 8 | a); }

static void descend_canon(Canon *C, const int *start) {
    int n = C->n, col[MAXN], distinct = 0;
    memcpy(col, start, sizeof col);
    for (u64 seen = 0; ; seen = 0) {
        for (int v = 0; v < n; v++) seen |= 1ull << col[v];
        distinct = __builtin_popcountll(seen);
        u64 s[MAXN] = {0};
        for (int i = 0; i < C->m; i++) {
            int a = C->x[i], b = C->y[i], c = C->z[i];
            s[a] += pair_hash(col[b], col[c]); s[b] += pair_hash(col[a], col[c]); s[c] += pair_hash(col[a], col[b]);
        }
        int fresh[MAXN]; u64 nv = 0;
        for (int v = 0; v < n; v++) {
            fresh[v] = 0;
            for (int u = 0; u < n; u++) fresh[v] += col[u] < col[v] || (col[u] == col[v] && s[u] < s[v]);
            nv |= 1ull << fresh[v];
        }
        memcpy(col, fresh, sizeof(int) * n);
        if (__builtin_popcountll(nv) == distinct) break;
    }
    if (distinct == n) {
        u128 f = 0;
        for (int i = 0; i < C->m; i++) f |= ONE << T[col[C->x[i]]][col[C->y[i]]][col[C->z[i]]];
        if (!C->any || f < C->best) { C->any = 1; C->best = f; C->autos = 0; }
        C->autos += f == C->best;
        return;
    }
    int cell = -1;
    for (int c = 0; c < n && cell < 0; c++) {
        int k = 0;
        for (int v = 0; v < n; v++) k += col[v] == c;
        if (k > 1) cell = c;
    }
    for (int v = 0; v < n; v++)
        if (col[v] == cell) {
            int h[MAXN] = {0};
            for (int u = 0; u < n; u++) h[u] = 2 * col[u] + (col[u] == cell && u != v);
            descend_canon(C, h);
        }
}

static u128 canon(int n, u128 f, u64 *autos) {
    Canon C = {.n = n};
    for (; f; f &= f - 1) { int i = lowest(f); C.x[C.m] = ta[i]; C.y[C.m] = tb[i]; C.z[C.m++] = tc[i]; }
    int zero[MAXN] = {0};
    descend_canon(&C, zero);
    *autos = C.autos;
    return C.best;
}

/* ---- links of the new point: delete pairs until every forbidden 4-cycle is hit ---- */
typedef struct { u128 *v; size_t n, cap, limit; } List;
static int cmp(const void *a, const void *b) { u128 x = *(const u128 *)a, y = *(const u128 *)b; return (x > y) - (x < y); }
static void unique(List *L) {
    if (!L->n) return;
    qsort(L->v, L->n, sizeof(u128), cmp);
    size_t k = 1;
    for (size_t i = 1; i < L->n; i++) if (L->v[i] != L->v[i - 1]) L->v[k++] = L->v[i];
    L->n = k;
}
static void push(List *L, u128 x) {
    if (L->n == L->cap) {
        if (L->n >= L->limit) { unique(L); L->limit = L->n * 2 > (1u << 20) ? L->n * 2 : 1u << 20; }
        if (L->n * 2 >= L->cap) {
            L->cap = L->cap ? L->cap * 2 : 1024;
            L->v = realloc(L->v, L->cap * sizeof(u128));
            if (!L->v) die("out of memory");
        }
    }
    L->v[L->n++] = x;
}

typedef struct { int m, nc, first; u64 c[700], all, link; u128 h; u64 links; List *out; } Search;

static void emit(Search *B, u64 deleted) {
    u64 a; B->links++; B->link = B->all & ~deleted;
    if (B->out) push(B->out, canon(B->m + 1, B->h | (u128)B->link << c3(B->m), &a));
}
static void leftovers(Search *B, u64 deleted, u64 others, int left) {    /* also delete up to `left` arbitrary pairs */
    emit(B, deleted);
    if (left) for (; others; others &= others - 1) leftovers(B, deleted | (others & -others), others & (others - 1), left - 1);
}
static int descend(Search *B, u64 deleted, u64 fixed, int left) {       /* returns 1 to stop (mode `first`) */
    u64 chosen = 0, used = 0; int fewest = 99, bound = 0;
    for (int i = 0; i < B->nc; i++) {
        if (B->c[i] & deleted) continue;
        u64 l = B->c[i] & ~fixed;
        if (!l) return 0;
        int k = __builtin_popcountll(l);
        if (k < fewest) { fewest = k; chosen = l; }
        if (!(l & used)) { used |= l; if (++bound > left) return 0; }   /* disjoint cycles need one deletion each */
    }
    if (!chosen) {
        if (B->first) { emit(B, deleted); return 1; }
        leftovers(B, deleted, B->all & ~deleted & ~fixed, left);
        return 0;
    }
    for (; chosen; chosen &= chosen - 1) {
        u64 x = chosen & -chosen;
        if (descend(B, deleted | x, fixed, left - 1)) return 1;
        fixed |= x;
    }
    return 0;
}
static void prepare(Search *B, int m, u128 h) {
    u64 links_of[MAXN] = {0};
    memset(B, 0, sizeof *B);
    B->m = m; B->h = h; B->all = (1ull << c2(m)) - 1;
    for (u128 f = h; f; f &= f - 1) {
        int i = lowest(f), a = ta[i], b = tb[i], c = tc[i];
        links_of[a] |= 1ull << P[b][c]; links_of[b] |= 1ull << P[a][c]; links_of[c] |= 1ull << P[a][b];
    }
    for (int i = 0; i < ncycle[m]; i++)
        for (int e = 0; e < m; e++)
            if ((links_of[e] & cycle[m][i]) == cycle[m][i]) { B->c[B->nc++] = cycle[m][i]; break; }
}

/* ---- levels ---- */
static u64 fact(int n) { return n < 2 ? 1 : n * fact(n - 1); }
static int degree(u128 f, int v) { int g = 0; for (; f; f &= f - 1) { int i = lowest(f); g += ta[i] == v || tb[i] == v || tc[i] == v; } return g; }
static void by_size(const List *L) {
    size_t k[121] = {0};
    for (size_t i = 0; i < L->n; i++) k[pc(L->v[i])]++;
    for (int i = 0; i < 121; i++) if (k[i]) printf(" %d:%zu", i, k[i]);
}

static List classes(int n, int size, const char *dir) {
    List R = {0};
    if (size < 0) size = 0;
    if (n == 3) { if (size == 0) push(&R, 0); if (size <= 1) push(&R, 1); return R; }
    char path[600], tmp[620];
    snprintf(path, sizeof path, "%s/%d-%d.txt", dir, n, size);
    FILE *F = fopen(path, "r");
    if (F) {
        u64 a, b; size_t expected;
        if (fscanf(F, "%zu", &expected) != 1) die("damaged file");
        while (fscanf(F, "%" SCNx64 " %" SCNx64, &a, &b) == 2) push(&R, (u128)a << 64 | b);
        fclose(F);
        if (R.n != expected) die("incomplete file");
        printf("n=%d, >= %d: %zu classes read from %s\n", n, size, R.n, path); fflush(stdout);
        return R;
    }
    int lower = size - 3 * size / n; if (lower < 0) lower = 0;
    List B = classes(n - 1, lower, dir);
    double t0 = omp_get_wtime();
    u64 lhs = 0, rhs = 0; size_t done = 0, step = B.n / 10 + 1;
#pragma omp parallel
    {
        List L = {0}; u64 own = 0;
#pragma omp for schedule(dynamic, 16)
        for (size_t i = 0; i < B.n; i++) {
            Search S; u64 autos; size_t k;
            canon(n - 1, B.v[i], &autos);
            prepare(&S, n - 1, B.v[i]);
            S.out = &L;
            int spare = c2(n - 1) - (size - pc(B.v[i]));
            if (spare >= 0) descend(&S, 0, 0, spare < c2(n - 1) ? spare : c2(n - 1));
            own += n * (fact(n - 1) / autos) * S.links;
#pragma omp atomic capture
            k = ++done;
            if (B.n > 20000 && k % step == 0) { printf("  n=%d: %zu/%zu bases, %.0f s\n", n, k, B.n, omp_get_wtime() - t0); fflush(stdout); }
        }
        unique(&L);
#pragma omp critical
        { for (size_t i = 0; i < L.n; i++) push(&R, L.v[i]); lhs += own; }
        free(L.v);
    }
    unique(&R);
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : rhs)
    for (size_t i = 0; i < R.n; i++) {
        u64 autos; int removable = 0, t = pc(R.v[i]);
        if (canon(n, R.v[i], &autos) != R.v[i]) die("unstable canonical form");
        for (int c = 0; c < ncopy[n]; c++) if ((R.v[i] & copy[n][c]) == copy[n][c]) die("class containing K(2,2,2)");
        for (int v = 0; v < n; v++) removable += t - degree(R.v[i], v) >= lower;
        rhs += fact(n) / autos * removable;
    }
    printf("n=%d, >= %d: %zu classes (", n, size, R.n); by_size(&R);
    printf(" ) from %zu bases, %.1f s; double count %" PRIu64 " = %" PRIu64 "%s\n", B.n, omp_get_wtime() - t0, lhs, rhs, lhs == rhs ? "" : " MISMATCH!");
    fflush(stdout);
    if (lhs != rhs) die("double count");
    free(B.v);
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    if (!(F = fopen(tmp, "w"))) die("cannot write");
    fprintf(F, "%zu\n", R.n);
    for (size_t i = 0; i < R.n; i++) fprintf(F, "%" PRIx64 " %" PRIx64 "\n", (u64)(R.v[i] >> 64), (u64)R.v[i]);
    if (fclose(F) || rename(tmp, path)) die("cannot write");
    return R;
}

int main(int argc, char **argv) {
    if (argc != 5 && argc != 7) die("usage: enumerate classes|max|decide N SIZE DIR [K PARTS]");
    int n = atoi(argv[2]), size = atoi(argv[3]);
    size_t part = argc == 7 ? atoi(argv[5]) : 0, parts = argc == 7 ? atoi(argv[6]) : 1;
    if (n < 4 || n > MAXN || part >= parts) die("bad parameters");
    tables();
    if (!strcmp(argv[1], "classes")) { classes(n, size, argv[4]); return 0; }
    int decide = !strcmp(argv[1], "decide");
    if (!decide && strcmp(argv[1], "max")) die("unknown command");
    List B = classes(n - 1, size - 3 * size / n, argv[4]);
    size_t count[121] = {0}, done = 0, handled = 0;
    double t0 = omp_get_wtime(); int largest = 0; u128 example = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : handled)
    for (size_t i = part; i < B.n; i += parts) {
        Search S; prepare(&S, n - 1, B.v[i]); S.first = 1;
        int k = 0; size_t h;
        if (decide) {
            k = c2(n - 1) - (size - pc(B.v[i]));
            if (k < 0 || !descend(&S, 0, 0, k)) S.link = 0;    /* does not reach SIZE: counted with the size of its base */
        } else
        while (!descend(&S, 0, 0, k)) k++;                   /* k = least number of pairs to delete */
        u128 f = B.v[i] | (u128)S.link << c3(n - 1);
        for (int c = 0; c < ncopy[n]; c++) if ((f & copy[n][c]) == copy[n][c]) die("extension containing K(2,2,2)");
        int t = pc(f); handled++;
#pragma omp critical
        { count[t]++; if (t > largest) { largest = t; example = f; } h = ++done; }
        if (h % 1000 == 0) { printf("  last step: %zu, %.0f s\n", h, omp_get_wtime() - t0); fflush(stdout); }
    }
    printf("n=%d, last step, part %zu of %zu: %zu of %zu bases, %.1f s; %s:", n, part, parts, handled, B.n, omp_get_wtime() - t0,
           decide ? "size found (or size of the base if it falls short)" : "largest extension of each base");
    for (int i = 0; i < 121; i++) if (count[i]) printf(" %d:%zu", i, count[i]);
    printf("\n%s with %d or more. Largest seen (%d):", largest >= size ? "FOUND" : "NONE", size, largest);
    for (; example; example &= example - 1) { int i = lowest(example); printf(" %d,%d,%d", ta[i] + 1, tb[i] + 1, tc[i] + 1); }
    printf("\n");
    return 0;
}
