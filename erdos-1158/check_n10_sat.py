"""Check the last step of enumerate.c for n = 10 by SAT. Needs python-sat.

  python check_n10_sat.py DIR/9-53.txt --processes 8                 # all 11730 classes, about 30 min
  python check_n10_sat.py DIR/9-52.txt --processes 8 --every 16000   # 401 of the 6407434 classes, about a minute

Reads a list of 9-point families written by enumerate.c. For each one it checks the literal definition, computes a canonical
form with the Python code of enumerate_extremal.py (all must differ), and finds by MaxSAT the largest extension to 10 points.
"""
import argparse
import collections
import itertools
import multiprocessing
import time

from pysat.examples.rc2 import RC2
from pysat.formula import WCNF

from enumerate_extremal import canonical

COLEX = [(a, b, c) for c in range(9) for b in range(c) for a in range(b)]      # bit order used by enumerate.c


def largest_extension(h):
    """Largest number of triples through a tenth point that can be added to h."""
    family, w = set(h), WCNF()
    x = {p: i + 1 for i, p in enumerate(itertools.combinations(range(9), 2))}
    pair = lambda a, b: (a, b) if a < b else (b, a)
    for a, p, q, r in itertools.combinations(range(9), 4):
        for b, c, d in ((p, q, r), (q, p, r), (r, p, q)):        # pairs {a,b} and {c,d}
            sides = [pair(a, c), pair(a, d), pair(b, c), pair(b, d)]
            if any(all(tuple(sorted((e, *s))) in family for s in sides) for e in range(9) if e not in (a, p, q, r)):
                w.append([-x[s] for s in sides])
    for v in x.values():
        w.append([v], weight=1)
    with RC2(w) as solver:
        solver.compute()
        return len(x) - solver.cost


def check(line):
    high, low = (int(v, 16) for v in line.split())
    mask = high << 64 | low
    h = tuple(sorted(t for i, t in enumerate(COLEX) if mask >> i & 1))
    family = set(h)
    for P in itertools.combinations(list(itertools.combinations(range(9), 2)), 3):
        if len({v for p in P for v in p}) == 6 and all(tuple(sorted(t)) in family for t in itertools.product(*P)):
            raise SystemExit(f"INVALID: {h} contains K(2,2,2)")
    return canonical(9, h)[0], len(h), len(h) + largest_extension(h)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("list")
    p.add_argument("--processes", type=int, default=1)
    p.add_argument("--every", type=int, default=1, help="take one class out of this many")
    a = p.parse_args()
    with open(a.list, encoding="ascii") as f:
        expected = int(next(f))
        lines, total = [], 0
        for line in f:
            if total % a.every == 0:
                lines.append(line)
            total += 1
    assert total == expected, "incomplete list"
    t0, forms, base, top = time.monotonic(), set(), collections.Counter(), collections.Counter()
    with multiprocessing.Pool(a.processes) as pool:
        for i, (form, size, best) in enumerate(pool.imap_unordered(check, lines, 4), 1):
            forms.add(form)
            base[size] += 1
            top[best] += 1
            if i % 1000 == 0:
                print(f"  {i}/{len(lines)}, {time.monotonic() - t0:.0f} s", flush=True)
    assert len(forms) == len(lines), "repeated class"
    print(f"{len(lines)} of {total} classes, all valid and distinct, by size {dict(sorted(base.items()))}")
    print(f"largest extension to 10 points: {dict(sorted(top.items()))} ({time.monotonic() - t0:.0f} s)")


if __name__ == "__main__":
    main()
