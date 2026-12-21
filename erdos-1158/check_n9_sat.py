"""Second proof that ex_3(9, K(2,2,2)) < 55, by SAT, not using the enumeration on 8 points. Needs python-sat.

  python check_n9_sat.py --size 55 --processes 8      # none (about 15 min)
  python check_n9_sat.py --size 54 --processes 2      # sanity check: finds an extension

A family with 55 triples on 9 points has a point of degree <= 18; 37 triples remain on 8 points, where some point has
degree <= floor(3m/8), so >= 24 remain on 7 points. The list of those 7-point families is certified complete by a direct
labelled count that uses no symmetry. For each one, SAT looks for all triples meeting the two new points at once.
It uses ex_3(8) = 38: every point has degree >= 55 - 38. A family with more than 55 contains one with exactly 55.
"""
import argparse
import collections
import itertools
import json
import math
import multiprocessing
import time

from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical195

from enumerate_extremal import classes


def copies(n):
    for P in itertools.combinations(list(itertools.combinations(range(n), 2)), 3):
        if len({x for p in P for x in p}) == 6:
            yield [tuple(sorted(q)) for q in itertools.product(*P)]


def direct_count(missing):
    """Labelled K(2,2,2)-free families on 7 points missing at most `missing` triples, by size. Uses no symmetry."""
    bit = {t: 1 << i for i, t in enumerate(itertools.combinations(range(7), 3))}
    all_copies, r = [sum(bit[t] for t in c) for c in copies(7)], collections.Counter()

    def descend(q, fixed, k, left):
        left = [c for c in left if not c & q]
        if not left:
            free = 35 - (q | fixed).bit_count()
            for j in range(k + 1):
                r[35 - q.bit_count() - j] += math.comb(free, j)
        elif k:
            free = min((c & ~fixed for c in left), key=int.bit_count)
            while free:
                x = free & -free
                free ^= x
                descend(q | x, fixed, k - 1, left)
                fixed |= x

    descend(0, 0, missing, all_copies)
    return dict(sorted(r.items()))


def extend(task):
    """Can h (7 points) be extended to 9 points with exactly `size` triples? The new points are 7 and 8."""
    h, size = task
    H, new_triples = set(h), [t for t in itertools.combinations(range(9), 3) if t[2] >= 7]
    x, top = {t: i + 1 for i, t in enumerate(new_triples)}, len(new_triples)
    with Cadical195() as s:
        for c in copies(9):
            if all(t in x or t in H for t in c) and any(t in x for t in c):
                s.add_clause([-x[t] for t in c if t in x])

        def cardinality(make, lits, k):
            nonlocal top
            if k <= 0 and make is CardEnc.atleast:
                return
            e = make(lits=lits, bound=k, top_id=top, encoding=EncType.seqcounter)
            top = max(top, e.nv)
            for c in e.clauses:
                s.add_clause(c)

        cardinality(CardEnc.equals, list(x.values()), size - len(h))
        cardinality(CardEnc.atmost, [x[t] for t in new_triples if 8 in t], 3 * size // 9)         # 8 has minimum degree
        for v in range(9):                   # without v at most ex_3(8) = 38 remain
            cardinality(CardEnc.atleast, [x[t] for t in new_triples if v in t], size - 38 - sum(v in t for t in h))
        if not s.solve():
            return None
        m = set(s.get_model())
        return [list(t) for t in h] + [list(t) for t in new_triples if x[t] in m]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--size", type=int, default=55)
    p.add_argument("--processes", type=int, default=8)
    a = p.parse_args()
    eight = a.size - 3 * a.size // 9
    minimum = eight - 3 * eight // 8
    classes7, labelled = classes(7, minimum), collections.Counter()
    for h, s in classes7.items():
        labelled[len(h)] += math.factorial(7) // s
    direct = direct_count(35 - minimum)
    print(f"7 points, >= {minimum}: {len(classes7)} classes; labelled {dict(sorted(labelled.items()))}; direct count {direct}", flush=True)
    if direct != dict(labelled):
        raise SystemExit("THE LIST ON 7 POINTS IS NOT COMPLETE")
    tasks = [(h, a.size) for h in sorted(classes7)]
    t0, hits = time.monotonic(), 0
    with multiprocessing.Pool(a.processes) as pool:
        for i, r in enumerate(pool.imap_unordered(extend, tasks), 1):
            if r:
                hits += 1
                print("EXTENDABLE", json.dumps({"n": 9, "triples": [[x + 1 for x in t] for t in r]}), flush=True)
                break
            if i % 50 == 0:
                print(f"  {i}/{len(tasks)}, {time.monotonic() - t0:.0f} s", flush=True)
    print(f"{'FOUND' if hits else 'NONE'} with {a.size} triples ({time.monotonic() - t0:.0f} s)")


if __name__ == "__main__":
    main()
