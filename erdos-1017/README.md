# Erdős problem 1017: exact values of f(n,k) for n = 8, 9, 10, 11

**Scope.** Let f(n,k) be the largest, over graphs with n vertices and k edges, of the least number of cliques that partition the edges. The problem asks for estimates of f(n,k) for k > n²/4. This is a finite computation for n = 8, 9, 10, 11. It does not bear on the asymptotic question, for which Plasma AI has announced an answer (github.com/plasma-ai/erdos-1017).

**Result.** All values of f(n,k) with k > n²/4 for n = 8 to 11. Each list starts at k = ⌊n²/4⌋ + 1 and ends at k = n(n−1)/2.

| n | k | f(n,k) |
|---|---|---|
| 8 | 17–28 | 15 14 13 12 11 10 9 9 10 9 7 1 |
| 9 | 21–36 | 19 18 17 16 15 14 13 13 12 11 11 10 11 10 8 1 |
| 10 | 26–45 | 24 23 22 21 20 19 18 17 16 15 14 13 12 12 13 12 12 11 9 1 |
| 11 | 31–55 | 29 28 27 26 25 24 23 22 21 20 19 18 17 16 15 15 14 14 14 14 14 14 13 10 1 |

The files in `tables/` also give the number of labelled graphs attaining each value, and one such graph.

**What the tables show.**
- With q = ⌊n²/4⌋, f(n, q+m) = q − m holds exactly up to m = 7, 7, 13, 15 for n = 8, 9, 10, 11. At the next m the value is one larger.
- f(n,k) is not monotone in k for n = 8, 9, 10: f(8,25) = 10 > f(8,24) = 9, f(9,33) = 11 > f(9,32) = 10, f(10,40) = 13 > f(10,39) = 12. For n = 11 it never increases in this range.

**Method.**
- n = 8 (`table8.c`): dynamic programming over all 2²⁸ labelled graphs. One clique of a partition contains the highest edge, so cp(E) = 1 + min cp(E∖Q) over the cliques Q containing it. No isomorphism is used.
- n = 9, 10, 11 (`extend.c`): the cliques of a partition through a vertex v split its neighbourhood into cliques C₁, …, C_r of G − v, so cp(G) = min (r + cp(G − v minus the edges inside the C_i)). This is applied until 8 vertices are left. The graphs are all one-vertex extensions of the isomorphism classes on n − 1 vertices (12346 on 8, 274668 on 9). For n = 10 and 11 the new vertex has minimum degree, so only classes with at least 21 edges on 9 vertices, or 26 on 10 (2331184 classes), are needed.

**Checks.**
- No graph is missing: for every n and k, the labelled graphs covered add up to C(n(n−1)/2, k) (for n = 11, modulo 2⁶⁴ after scaling by 27720).
- The same recursion gives the values for n ≤ 7 in the site's working report on this problem.
- n = 8 and 9 (`check_sat.py`): a separate Python program with its own canonical form checks that the classes with k > n²/4 (2481 and 59924) are distinct and as many as Burnside's lemma gives. A SAT solver (CaDiCaL) then confirms every value and every count of labelled graphs attaining it.
- n = 10 and 11, upper bounds (`certify.c`): for each extension (5156979 and 415424664), a program that shares no code with the computation finds an explicit partition into at most f(n,k) cliques and checks it edge by edge. When two values for n = 10 were lowered by one on purpose, it reported the failing graphs.
- Lower bounds, all n (`check_lower.py`): integer programming (HiGHS) confirms that the listed graph for each k needs exactly f(n,k) cliques.
- n = 10 was also computed without the minimum-degree restriction, with the same values and counts.

**Quick review.** The commands in the README compute the four tables in under a minute on 8 cores (256 MB of memory per process). `certify.c` takes a few seconds for n = 10 and about 7 minutes for n = 11; it is the shortest route to trusting the upper bounds, and `check_lower.py` the lower ones.

**Novelty.** The site's working report (29 July 2026) has the table for n ≤ 7 and says n = 8 was not run. We found no values for n ≥ 8 on GitHub, Zenodo, arXiv or the OEIS (searched 21 December 2026).

**What is not claimed.** Nothing is proved for n ≥ 12. For n = 10 and 11, the numbers of labelled graphs attaining each value come from `extend.c` only; the separate checks cover the values, not those counts. The list of classes on 10 vertices was produced by one program; its completeness rests on the totals above.

## Running it

A C compiler with GCC builtins (GCC, Clang or zig cc) and Python 3.12 or later.

```
gcc -O3 -march=native -o table8 table8.c
gcc -O3 -march=native -o extend extend.c
gcc -O3 -march=native -o certify10 certify.c
gcc -O3 -march=native -DN=11 -o certify11 certify.c

./table8 8                                                         # n = 8, 5 s
./extend table t8 && ./extend nine t8 classes9 classes8            # n = 9, 15 s
for K in 0 1 2 3 4 5 6 7; do ./extend ten t8 classes9 $K 8 > ten.$K & done; wait
python merge.py 10 ten.?                                           # n = 10
for K in 0 1 2 3 4 5 6 7; do ./extend classes10 classes9 c10.$K $K 8 & done; wait
./extend merge classes10 c10.?
for K in 0 1 2 3 4 5 6 7; do ./extend eleven t8 classes10 $K 8 > eleven.$K & done; wait
python merge.py 11 eleven.?                                        # n = 11

# separate checks
for K in 0 1 2 3 4 5 6 7; do ./certify10 classes9 tables/n10.txt $K 8 > cert10.$K & done; wait
python merge.py 10 cert10.?
for K in 0 1 2 3 4 5 6 7; do ./certify11 classes10 tables/n11.txt $K 8 > cert11.$K & done; wait
python merge.py 11 cert11.?
pip install python-sat scipy
python check_sat.py tables/n8.txt classes8 8
python check_sat.py tables/n9.txt classes9 8
python check_lower.py tables/n11.txt 3
```

In the tables, a graph is a number: edge {i,j}, i < j, is bit j(j−1)/2 + i.
