# Erdős problem 65: K_{k,n−k} minimises the reciprocal sum of cycle lengths for n = 12 to 15

**Scope.** For a graph G let s(G) be the sum of 1/l over the distinct cycle lengths l of G. The second question of the problem, in the form Erdős gave it in 1981, asks whether K_{k,n−k} minimises s among graphs with n vertices and at least k(n−k) edges, for k ≤ n/2. Its value is B_k = 1/4 + 1/6 + … + 1/(2k). Milojević, Montgomery, Pokrovskiy and Sudakov (arXiv:2609.26401) prove this for all sufficiently large k. This is a finite computation for small n; it proves nothing for all n.

**Prior work.** Arhan Canli checked the conjecture for all n ≤ 11, and the stronger form below for 3 ≤ k ≤ 5 and n ≤ 11 (github.com/arhancanli/quantavane-harmonic-cycle-lengths, 12 December 2026). The working report on this site covers n ≤ 10. **What is new here is n = 12, 13, 14 and 15.**

**Result.** For n = 12 to 15 and every k with 2 ≤ k ≤ n/2:
1. Every graph with n vertices and at least k(n−k) edges has s(G) ≥ B_k, with equality only for K_{k,n−k}.
2. For k ≥ 3, s(G) ≥ B_k already holds with more than (k−1)(n−k+1) edges, the condition used in arXiv:2609.26401. For k = 2 this is false (the cycle C_n has n edges and s = 1/n), as Canli noted.

The tables give, for n = 4 to 15 and every number of edges m from n to ⌊n²/4⌋, the exact minimum of s and the number of isomorphism classes attaining it. For example, the least m for which every graph with m edges has s ≥ 1/4 is 16, 17, 19, 20 for n = 12, 13, 14, 15. It equals ⌊3n/2⌋ − 2 for every n from 4 to 15 except n = 5, where it is 6. We only observe this.

**Method** (`extend.c`).
- Adding edges never removes a cycle length, so it is enough to treat each exact number of edges m. If a graph with more than k(n−k) edges had s = B_k, its subgraphs with k(n−k) edges would all be K_{k,n−k}, and the extra edge would close a triangle, which raises s.
- For the least k with k(n−k) ≥ m, a subgraph of K_{k,n−k} with m edges has s ≤ B_k. So the minimum is found among the graphs with s ≤ B_k, and the program builds all of them.
- Deleting a vertex does not increase s. Every such graph therefore comes from a graph on n − 1 vertices, also with s ≤ B_k, by adding a vertex of minimum degree. The program goes up one vertex at a time and keeps one graph per isomorphism class. For n = 15 this leaves 383941 classes at the last level.

**Checks.**
- At every level and for every class G, the number of labelled ways in which G was built must equal (vertices of minimum degree of G)·n!/|Aut G|. The program stops otherwise.
- For n = 4 to 10, all 50 rows agree with the output files published by Canli, whose programs are unrelated to ours and use nauty: the minimum, the number of classes attaining it, and the number of classes with s ≤ B_k.
- With no pruning, the program gives all 274668 graphs on 9 vertices and the same table.
- With much weaker pruning (the same bound for every number of edges), n = 10 to 13 give identical files.
- `check.py`, a separate Python program, recomputes n = 6, 7, 8 from all graphs. For n = 8 to 15 it recomputes s for every stored minimiser (14125 for n = 15), and checks that no two are isomorphic and that the one with k(n−k) edges is K_{k,n−k}.

**Quick review.** `extend.c` takes under 2 seconds for n = 13, about 8 for n = 14 and about 45 for n = 15, on one core.

**Novelty.** We found nothing for n ≥ 12 on GitHub, Zenodo or arXiv (searched 21 December 2026).

**What is not claimed.** Nothing is proved for n ≥ 16. For n = 12 to 15, that no graph is missing rests on one program, `extend.c`, and on the checks above; `check.py` only examines the graphs that program outputs.

## Running it

A C compiler with GCC builtins (GCC, Clang or zig cc) and Python 3.12 or later. No packages are needed.

```
gcc -O3 -march=native -o extend extend.c
for n in 4 5 6 7 8 9 10 11 12 13 14 15; do ./extend $n min$n > out$n.txt; diff out$n.txt tables/n$n.txt; done

# checks
./extend 9 all9 all                                  # no pruning
./extend 13 loose13 loose && cmp loose13 min13       # weaker pruning, about 40 s
python check.py all 8 tables/n8.txt                  # about 1 minute or more
python check.py minima 15 tables/n15.txt min15
```

In the tables, `min` and `B` are in units of 1/360360, `classes` is the number of isomorphism classes attaining the minimum, `built` the
number of classes with s ≤ B, and `BELOW` marks rows whose minimum is below B (all of them have k = 2).
