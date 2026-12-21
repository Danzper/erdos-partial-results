# Erdős problem 563: F(n,α) for n ≤ 13, and diagonal set Ramsey numbers for 6 to 10 vertices

**Scope.** F(n,α) is the least m for which K_n has a 2-colouring where every set X of at least m vertices has more than α·C(|X|,2) edges of each colour. The problem asks for F(n,α) ~ c_α log n for 0 ≤ α < 1/2. This is a finite computation for small n; it says nothing about the asymptotic question.

**Prior work.** The working report on this site gives F(n,α) for n ≤ 7 and every α, and reduces the problem to finite Ramsey numbers: by averaging, only sets of exactly m vertices matter. Write R(k,m) for the least p such that every 2-colouring of K_p has k vertices spanning at least m edges of one colour. Then F(n,α) is the least k with R(k, C(k,2) − ⌊α·C(k,2)⌋) > n. These are the diagonal set Ramsey numbers of Bolze and Harborth (1981). The case k = 5 is known except R(5,10) = R(5,5) (Harborth 1993; Guo and Wan, arXiv:2610.29584). Guo and Yang's preprint on R(6,m;4,n) (December 2026) lists the determined cases, and none has k ≥ 6 for both colours.

**Result 1: F(n,α) for 8 ≤ n ≤ 13 and every α in [0,1/2).** Each entry is an interval of α, then the value of F.
- n = 8, 9: [0,1/3) 4; [1/3,2/5) 5; [2/5,10/21) 7; [10/21,1/2) 8
- n = 10: [0,1/6) 4; [1/6,3/10) 5; [3/10,1/3) 6; [1/3,3/7) 7; [3/7,13/28) 8; [13/28,17/36) 9; [17/36,22/45) 10; [22/45,1/2) 11
- n = 11: [0,1/6) 4; [1/6,3/10) 5; [3/10,1/3) 6; [1/3,8/21) 7; [8/21,3/7) 8; [3/7,17/36) 9; [17/36,22/45) 10; [22/45,27/55) 11; [27/55,1/2) 12
- n = 12, 13: [0,1/6) 4; [1/6,3/10) 5; [3/10,1/3) 6; [1/3,8/21) 7; [8/21,3/7) 8; [3/7,4/9) 9; [4/9,7/15) 10; [7/15,27/55) 11; [27/55,1/2) 12

The same data give F(n,α) for n = 14, 15 when α < 5/12, and for n = 16, 17 when α < 5/14 (`table.py`). The entries with F ≤ 5, and some interval ends, use the known values for k = 4 and 5.

**Result 2: the numbers behind it.**
- R(6,9) = 8, R(6,10) = 10, R(6,11) = 14, R(6,12) ≥ 19
- R(7,12) = 10, R(7,13) = 11, R(7,14) = 14, R(7,15) ≥ 18
- R(8,15) = 10, R(8,16) = 11, R(8,17) = 14, R(8,18) = 15, R(8,19) ≥ 18
- R(9,19) = 10, R(9,20) = 12, R(9,21) = 14, R(9,22) ≥ 16
- R(10,24) = 12

**Method** (`extend.c`). Deleting a vertex from a good colouring (one with no such k vertices) leaves a good colouring. So the program builds all good colourings on 2, 3, 4, … vertices, one per isomorphism class, adding one vertex at a time, until none is left. The largest level is for R(8,18): 52076536 classes on 12 vertices.

For n = 12 and 13, the last intervals also use the circulant graph on Z_13 with differences ±1, ±2, ±3: every 10, 11 and 12 of its vertices span fewer than 25, 29 and 34 edges of each colour, respectively.

**Checks.**
- At every level and for every class G, the number of labelled ways in which G was built must equal p!/|Aut G|. The program stops otherwise.
- The program reproduces all 115 published values we ran (50 of the 5-against-5 table and 65 of the 6-against-4 table; 47 of them are larger than the trivial minimum). It also gives the same number of graphs at every level as the two censuses in arXiv:2610.29584.
- The same method gives rows n = 6 and 7 of the report on this site.
- Every lower bound has an explicit colouring in `examples.txt`, checked by brute force.
- `check.py`, a separate Python program, confirms the upper bounds for k = 6 to 9 in another way, except R(8,18) ≤ 15, which it did not finish in 40 minutes: it starts from the graphs on 7 vertices in the Read–Wilson atlas and shows with a SAT solver that none can be completed.
- R(10,24) ≤ 12 also has a short proof. On 12 vertices, every pair u, v would satisfy E − d(u) − d(v) + a(u,v) ∈ {22, 23}, where E is the number of edges of one colour, d is the degree and a(u,v) is 1 if uv is an edge and 0 if not. Summing over v gives d(u) ∈ {E − 28, E − 27}, and then summing over u gives E = 33, with six vertices of degree 5 and six of degree 6. The first six are pairwise non-adjacent, so they send 30 edges to the other six. Those are pairwise adjacent, so they can receive only 6.

**Quick review.** `python table.py` rebuilds the table at once, `python check.py examples examples.txt` checks the lower bounds in seconds, and `./extend 6 11 6 11 4` takes about 2 seconds.

**Novelty.** We found no published values for k ≥ 6 (searched 21 December 2026). Two older papers were not accessible to us and could overlap with Result 2: Harborth and Mengersen, "Ramsey numbers for graph sets with fixed numbers of edges" (1991), and Brandes, Gronau, Harborth and Schwahn, "Ramsey numbers for sets of small graphs" (1994).

**What is not claimed.** The upper bound R(8,18) ≤ 15 rests on one program, `extend.c`, and its internal checks; Result 1 does not use it. Nothing is claimed about the limit or the constant c_α. The values for k = 4 and 5 are not ours.

## Running it

A C compiler with GCC builtins (GCC, Clang or zig cc) and Python 3.12 or later. `check.py impossible` needs `pip install python-sat networkx`.

```
gcc -O3 -march=native -o extend extend.c -lpthread
./extend 6 11 6 11 4                         # R(6,11), 4 threads
./extend 9 21 9 21 8                         # under a minute
./extend 8 18 8 18 8 40000000                # about 15 minutes and 3 to 4 GB of memory
python table.py                              # F(n,α) from the numbers
python check.py examples examples.txt        # lower bounds
python check.py impossible 6 11 6 11 14 4    # R(6,11) <= 14 with SAT
```

`counts.txt` has the number of isomorphism classes of good colourings at every level; `(stopped …)` marks the cases that were too large.
In the programs, `R(s,m;t,n)` allows different conditions for each colour, and R(k,m) above is `R(k,m;k,m)`.
