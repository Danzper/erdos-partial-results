# Erdős problem 1158: exact values of ex₃(n, K(2,2,2)) for n ≤ 10

**Scope.** The problem asks whether ex_t(n, K_t(r)) ≥ n^{t − r^{1−t} − o(1)} for all t, r ≥ 2. This is a finite computation for t = 3, r = 2. It does not bear on the asymptotic question.

**Result.** Let ex₃(n) be the maximum number of triples on n points containing no K(2,2,2), that is, no three disjoint pairs with all 8 transversal triples present.

| n | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| ex₃(n) | 16 | 28 | 38 | 54 | 73 | 95–100 |

Up to isomorphism there are 3, 1 and 24 extremal families for n = 6, 7 and 8.

**Lower bounds.** The families for n = 7 to 11 are in `witnesses/`; `verify.py` checks them against the literal definition.

**Upper bounds, n ≤ 9.** In a family of m triples on n points, some point has degree at most ⌊3m/n⌋. Deleting it leaves a K(2,2,2)-free family on n − 1 points with at least m − ⌊3m/n⌋ triples, and this bound does not decrease with m. So all families with at least m triples are found by extending those with at least m − ⌊3m/n⌋ triples on n − 1 points. `enumerate_extremal.py` does this recursively, up to isomorphism:
- n = 8, size 39: from the 96 classes on 7 points with at least 25 triples, none extends.
- n = 9, size 55: from the 5334 classes on 8 points with at least 37 triples, none extends.

**Upper bound, n = 10.** The same method, in C (`enumerate.c`, written separately from the Python code):
- size 75: from the 11730 classes on 9 points with at least 53 triples, none extends; the largest extension has 73.
- size 74: from the 6407434 classes on 9 points with at least 52 triples, none extends (26 minutes on 8 threads). Those classes come from the 7857674 classes on 8 points with at least 35 triples.

**Upper bound, n = 11.** Averaging over deleted points gives ⌊73·11/8⌋ = 100.

**Independent checks.**
- n = 7: the classes with at least 24 triples give the labelled counts 3622605, 193347, 15435, 945, 30 (for 24, …, 28 triples), equal to a direct count that uses no symmetry.
- n = 8: for each of the 96 classes on 7 points, a SAT solver (CaDiCaL) also finds no extension to 39.
- n = 9: `check_n9_sat.py` starts from the 1018 classes on 7 points with at least 24 triples and adds the last two points at once by SAT, bypassing the enumeration on 8 points. It uses ex₃(8) = 38. All 1018 cases are UNSAT for 55 triples (15 minutes on 8 processes). No DRAT proofs were saved.
- n = 10, all levels: `enumerate.c` gives the same class counts as the Python program for n = 7 (at least 22 triples) and n = 8 (at least 37), and also finds no family of 55 on 9 points. At each level it counts the pairs (labelled family, deleted point) both from the bases and from the classes found, and the two totals agree (11995419250080 for the 6407434 classes).
- n = 10, last step: `check_n10_sat.py` recomputes the largest extension by MaxSAT. For all 11730 classes with at least 53 triples it gives the same distribution as the C program. For the 6407434 classes with at least 52 it was run only on 401 evenly spaced ones, also with the same distribution (at most 72).
- As a positive control, the search that finds nothing for 74 does find families when asked for 73.

**Quick review.** The completeness of the lists is what the upper bounds rest on. `./enumerate max 9 55 lists` takes about a second and certifies it at every level up to n = 8 by double counting. Each class F found contributes n!/|Aut F| labelled families times its admissible deleted points; each base H contributes n·(n−1)!/|Aut H| times its number of extensions. A missed class, a class listed twice under two canonical forms, or a wrong |Aut| would normally make the totals differ, and the program aborts. `./enumerate max 10 75 lists` takes a minute and gives 73 ≤ ex₃(10) ≤ 74; `./enumerate decide 10 74 lists` rules out 74 and can be split into parts.

**Novelty.** We found no published values for n ≥ 7, and 16, 28, 38, 54 is not in the OEIS (searched 21 December 2026). A search engine still shows a snippet of a now-deleted issue in teorth/erdosproblems (#620) reporting values for n ≤ 6; we could not read it, and we claim nothing new for n ≤ 6.

**What is not claimed.** n = 11 is not settled, and its lower bound comes from a short local search. The list of 6407434 classes on 9 points was produced by one program only; its completeness rests on the argument above and the double count.

## Running it

```
python verify.py witnesses/n9_54.json
python enumerate_extremal.py --n 8 --size 39
python enumerate_extremal.py --n 9 --size 55 --processes 8
pip install python-sat && python check_n9_sat.py --size 55 --processes 8

gcc -O3 -march=native -fopenmp -o enumerate enumerate.c && mkdir lists
./enumerate max 10 75 lists          # one minute
./enumerate decide 10 74 lists       # 26 minutes on 8 threads, about 300 MB in lists/
python check_n10_sat.py lists/9-53.txt --processes 8
python check_n10_sat.py lists/9-52.txt --processes 8 --every 16000
```
