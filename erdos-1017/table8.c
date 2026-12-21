/* Erdős problem 1017: f(n,k) = max over graphs with n vertices and k edges of the least number of cliques
   partitioning the edge set.

   Runs over all 2^(n(n-1)/2) LABELLED graphs on n <= 8 vertices; no isomorphism is used. A graph is a bit mask E.
   Exactly one clique Q of a partition contains the highest edge of E, so cp[E] = 1 + min cp[E \ Q] over the cliques Q of E
   containing it, and E \ Q < E.

   Usage: table8 N          (N = 8 uses 256 MB)
   Prints, for each k: f(n,k), the number of labelled graphs attaining it, and one of them.
   Edge {i,j}, i < j, is bit j(j-1)/2 + i. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

int main(int argc, char **argv) {
    int n = argc > 1 ? atoi(argv[1]) : 0;
    if (n < 2 || n > 8) { fprintf(stderr, "N must be 2..8\n"); return 2; }
    int m = n * (n - 1) / 2;
    static uint32_t list[28][64]; static int count[28];
    for (int s = 0; s < 1 << n; s++) {                     /* each clique, listed under its highest edge */
        uint32_t q = 0; int top = -1;
        for (int j = 1; j < n; j++) for (int i = 0; i < j; i++)
            if (s >> i & 1 && s >> j & 1) { top = j * (j - 1) / 2 + i; q |= 1u << top; }
        if (top >= 0) list[top][count[top]++] = q;
    }
    uint32_t total = 1u << m;
    uint8_t *cp = malloc(total);
    if (!cp) { fprintf(stderr, "out of memory\n"); return 1; }
    int f[29] = {0}; uint64_t attained[29] = {0}, graphs[29] = {0}; uint32_t witness[29] = {0};
    cp[0] = 0; attained[0] = graphs[0] = 1;
    for (uint32_t e = 1; e < total; e++) {
        int a = 31 - __builtin_clz(e), best = 255, k = __builtin_popcount(e);
        for (int t = 0; t < count[a]; t++) {
            uint32_t q = list[a][t];
            if ((e & q) == q && cp[e ^ q] < best) best = cp[e ^ q];
        }
        cp[e] = ++best; graphs[k]++;
        if (best > f[k]) { f[k] = best; attained[k] = 1; witness[k] = e; }
        else if (best == f[k]) attained[k]++;
    }
    for (int k = 0; k <= m; k++)
        printf("n=%d k=%d f=%d attained=%llu of=%llu witness=%u\n", n, k, f[k],
               (unsigned long long)attained[k], (unsigned long long)graphs[k], witness[k]);
    free(cp); return 0;
}
