# Erdős problem 1158: exact values of ex₃(n, K(2,2,2)) for n ≤ 9

**Scope.** The problem asks whether ex_t(n, K_t(r)) ≥ n^{t − r^{1−t} − o(1)} for all t, r ≥ 2. This is a finite computation for t = 3, r = 2. It does not bear on the asymptotic question.

**Result.** Let ex₃(n) be the maximum number of triples on n points containing no K(2,2,2), that is, no three disjoint pairs with all 8 transversal triples present.

| n | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| ex₃(n) | 16 | 28 | 38 | 54 | 72–77 | 95–105 |

Up to isomorphism there are 3, 1 and 24 extremal families for n = 6, 7 and 8.

**Lower bounds.** The families for n = 7 to 11 are in `witnesses/`; `verify.py` checks them against the literal definition.

**Upper bounds, n ≤ 9.** In a family of m triples on n points, some point has degree at most ⌊3m/n⌋. Deleting it leaves a K(2,2,2)-free family on n − 1 points with at least m − ⌊3m/n⌋ triples, and this bound does not decrease with m. So all families with at least m triples are found by extending those with at least m − ⌊3m/n⌋ triples on n − 1 points. `enumerate_extremal.py` does this recursively, up to isomorphism:
- n = 8, size 39: from the 96 classes on 7 points with at least 25 triples, none extends.
- n = 9, size 55: from the 5334 classes on 8 points with at least 37 triples, none extends.

**Upper bounds, n = 10 and 11.** Averaging over deleted points gives ⌊54·10/7⌋ = 77 and ⌊77·11/8⌋ = 105.

**Independent checks.**
- n = 7: the classes with at least 24 triples give the labelled counts 3622605, 193347, 15435, 945, 30 (for 24, …, 28 triples), equal to a direct count that uses no symmetry.
- n = 8: for each of the 96 classes on 7 points, a SAT solver (CaDiCaL) also finds no extension to 39.
- n = 9: `check_n9_sat.py` starts from the 1018 classes on 7 points with at least 24 triples and adds the last two points at once by SAT, bypassing the enumeration on 8 points. It uses ex₃(8) = 38. All 1018 cases are UNSAT for 55 triples (15 minutes on 8 processes). No DRAT proofs were saved.

**Novelty.** We found no published values for n ≥ 7, and 16, 28, 38, 54 is not in the OEIS (searched 21 December 2026). A search engine still shows a snippet of a now-deleted issue in teorth/erdosproblems (#620) reporting values for n ≤ 6; we could not read it, and we claim nothing new for n ≤ 6.

**What is not claimed.** n = 10 and 11 are not settled, and the lower bounds there come from a short local search.

## Running it

```
python verify.py witnesses/n9_54.json
python enumerate_extremal.py --n 8 --size 39
python enumerate_extremal.py --n 9 --size 55 --processes 8
pip install python-sat && python check_n9_sat.py --size 55 --processes 8
```
