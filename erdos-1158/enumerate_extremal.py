"""Exact ex_3(n) := ex_3(n, K(2,2,2)) for small n, by exhaustive enumeration up to isomorphism. Standard library only.

  python enumerate_extremal.py --n 8 --size 39                  # none: ex_3(8) < 39
  python enumerate_extremal.py --n 9 --size 55 --processes 8    # none: ex_3(9) < 55 (about 90 s)

Why it is exhaustive: in a family of m triples on n points some point has degree at most floor(3m/n). Deleting it leaves a
K(2,2,2)-free family on n-1 points with at least m - floor(3m/n) triples, a bound that does not decrease with m. So every
family with >= size triples extends one with >= size - floor(3 size/n) triples on n-1 points, and we enumerate recursively.
"""
import argparse
import itertools
import math
import multiprocessing
import time


def all_triples(n):
    return list(itertools.combinations(range(n), 3))


def canonical(n, h):
    """Canonical form of h (a set of triples) and |Aut(h)|: colour refinement plus individualisation."""
    at = [[] for _ in range(n)]
    for a, b, c in h:
        at[a].append((b, c))
        at[b].append((a, c))
        at[c].append((a, b))

    def refine(color):
        while True:
            signature = [(color[v], sorted((color[a], color[b]) if color[a] < color[b] else (color[b], color[a])
                                       for a, b in at[v])) for v in range(n)]
            order, i = {}, 0
            for v in sorted(range(n), key=signature.__getitem__):
                order.setdefault((signature[v][0], tuple(signature[v][1])), i)
                i += 1
            new = [order[(f[0], tuple(f[1]))] for f in signature]
            if len(set(new)) == len(set(color)):
                return new
            color = new

    best, autos = None, 0

    def descend(color):
        nonlocal best, autos
        color = refine(color)
        cells = {}
        for v, c in enumerate(color):
            cells.setdefault(c, []).append(v)
        cell = next((cells[c] for c in sorted(cells) if len(cells[c]) > 1), None)
        if cell is None:
            form = tuple(sorted(tuple(sorted((color[a], color[b], color[c]))) for a, b, c in h))
            if best is None or form < best:
                best, autos = form, 0
            autos += form == best
            return
        for v in cell:                      # v goes before the rest of its cell
            descend([2 * c + (c == color[v] and u != v) for u, c in enumerate(color)])

    descend([0] * n)
    return best, autos


def extensions(n, h, minimum):
    """Links (sets of pairs) of a new point extending h (on n points) by at least `minimum` triples."""
    pairs = list(itertools.combinations(range(n), 2))
    bit = {p: 1 << i for i, p in enumerate(pairs)}
    h, cycles = set(h), set()
    pair = lambda a, b: (a, b) if a < b else (b, a)
    for four in itertools.combinations(range(n), 4):
        a, x, y, z = four
        for b, c, d in ((x, y, z), (y, x, z), (z, x, y)):    # pairs {a,b} and {c,d}
            sides = [pair(a, c), pair(a, d), pair(b, c), pair(b, d)]
            if any(all(tuple(sorted((e, *l))) in h for l in sides) for e in range(n) if e not in four):
                cycles.add(sum(bit[l] for l in sides))
    cycles = sorted(cycles)
    # Delete pairs until every forbidden 4-cycle is hit; `fixed` avoids repeating a choice
    out, spare = [], len(pairs) - minimum

    def descend(deleted, fixed, left):
        for c in cycles:
            if not c & deleted:
                if not left:
                    return
                free = c & ~fixed
                while free:
                    x = free & -free
                    free ^= x
                    descend(deleted | x, fixed, left - 1)
                    fixed |= x
                return
        rest = [b for b in bit.values() if not b & (deleted | fixed)]
        for k in range(left + 1):
            for more in itertools.combinations(rest, k):
                out.append(deleted | sum(more))

    if spare >= 0:
        descend(0, 0, spare)
    return [[p for p, b in bit.items() if not b & q] for q in out]


def _extend(task):
    """Classes on n points coming from one class on n-1 points."""
    n, h, minimum = task
    return dict(canonical(n, h + tuple((a, b, n - 1) for a, b in link)) for link in extensions(n - 1, h, minimum))


def classes(n, size, verbose=False, processes=1):
    """{canonical form: |Aut|} of the K(2,2,2)-free families on n points with at least `size` triples."""
    if size > math.comb(n, 3):
        return {}
    if n == 3:
        return {f: 6 for f in ((), ((0, 1, 2),)) if len(f) >= size}
    size = max(size, 0)
    base = classes(n - 1, size - 3 * size // n, verbose, processes)
    t0, found = time.monotonic(), {}
    tasks = [(n, h, size - len(h)) for h in sorted(base, key=len, reverse=True)]
    # not worth starting processes for a few bases
    pool = multiprocessing.Pool(processes) if processes > 1 and len(tasks) > 100 else None
    try:
        for i, fresh in enumerate((pool.imap_unordered if pool else map)(_extend, tasks), 1):
            found.update(fresh)
            if verbose and i % 1000 == 0:
                print(f"    n={n}: {i}/{len(base)} bases, {len(found)} classes, {time.monotonic() - t0:.0f} s", flush=True)
    finally:
        if pool:
            pool.terminate()
            pool.join()
    if verbose:
        by_size = {k: sum(len(f) == k for f in found) for k in sorted({len(f) for f in found})}
        print(f"  n={n}, >= {size} triples: {len(found)} classes {by_size} from {len(base)} bases ({time.monotonic() - t0:.1f} s)", flush=True)
    return found


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, required=True)
    p.add_argument("--size", type=int, required=True)
    p.add_argument("--processes", type=int, default=1)
    a = p.parse_args()
    found = classes(a.n, a.size, True, a.processes)
    print(f"ex_3({a.n}) = {max(map(len, found))}" if found else f"NONE: ex_3({a.n}) < {a.size}")


if __name__ == "__main__":
    main()
