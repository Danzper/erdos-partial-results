"""Separate check of the tables for n = 8 and n = 9, with SAT and another canonical form.

For each k > n^2/4: the classes in the list are pairwise non-isomorphic and as many as Burnside's lemma gives, so none is missing;
every one has a partition into at most f(n,k) cliques; and the labelled graphs with none into f(n,k) - 1 are as many as in the table.

Usage: python check_sat.py TABLE.txt CLASSES.txt [PROCESSES]      (pip install python-sat)
"""
import itertools, math, re, sys, time
from collections import Counter, defaultdict
from fractions import Fraction
from multiprocessing import Pool
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical153

def refine(adj, colour):
    """Refines an ordered vertex colouring until it is stable."""
    while True:
        sig = [(colour[v], tuple(sorted(colour[u] for u in adj[v]))) for v in range(len(adj))]
        order = {s: i for i, s in enumerate(sorted(set(sig)))}
        new = [order[s] for s in sig]
        if len(order) == len(set(colour)): return new
        colour = new

def canonical(N, edges):
    """(canonical form, |Aut|) by individualisation and refinement; of the twins in a cell one is tried, counted for all."""
    adj = [set() for _ in range(N)]; leaves = Counter()
    for a, b in edges: adj[a].add(b); adj[b].add(a)
    def descend(colour, weight):
        colour = refine(adj, colour); c = Counter(colour); big = [x for x in sorted(c) if c[x] > 1]
        if not big:
            leaves[tuple(sorted(tuple(sorted((colour[a], colour[b]))) for a, b in edges))] += weight; return
        cell = [v for v in range(N) if colour[v] == big[0]]
        while cell:
            v = cell[0]; twins = [w for w in cell if adj[v] - {w} == adj[w] - {v}]
            cell = [w for w in cell if w not in twins]
            descend([2 * x + (u != v) for u, x in enumerate(colour)], weight * len(twins))
    descend([0] * N, 1); form = min(leaves); return form, leaves[form]


def count_classes(n):
    """Number of graphs on n vertices up to isomorphism, by number of edges (Burnside)."""
    m = n * (n - 1) // 2; total = [Fraction(0)] * (m + 1)
    def partitions(r, limit):
        if r == 0: yield (); return
        for x in range(min(r, limit), 0, -1):
            for rest in partitions(r - x, x): yield (x,) + rest
    for p in partitions(n, n):
        z = math.prod(p) * math.prod(math.factorial(v) for v in Counter(p).values())
        cycles = [l for l in p for _ in range((l - 1) // 2)] + [l // 2 for l in p if l % 2 == 0]
        for a, b in itertools.combinations(p, 2): cycles += [math.lcm(a, b)] * math.gcd(a, b)
        poly = [1] + [0] * m
        for c in cycles:
            for i in range(m, c - 1, -1): poly[i] += poly[i - c]
        for i in range(m + 1): total[i] += Fraction(poly[i], z)
    return [int(x) for x in total]

def partitions_into(n, edges, limit):
    """Can the edges be partitioned into at most `limit` cliques? (SAT)"""
    if limit < 0: return False
    A = {frozenset(a) for a in edges}; by = {a: [] for a in A}; i = 0
    for t in range(2, n + 1):
        for s in itertools.combinations(range(n), t):
            pairs = [frozenset(x) for x in itertools.combinations(s, 2)]
            if all(x in A for x in pairs):
                i += 1
                for x in pairs: by[x].append(i)
    cl = CardEnc.atmost(lits=list(range(1, i + 1)), bound=limit, encoding=EncType.seqcounter).clauses if limit < i else []
    for v in by.values():
        cl = cl + [v] + [[-a, -b] for a, b in itertools.combinations(v, 2)]
    with Cadical153(bootstrap_with=cl) as s: return s.solve()

def chunk(x):
    n, masks, f = x; pairs = [(i, j) for j in range(n) for i in range(j)]; res = []
    for w in masks:
        G = [a for i, a in enumerate(pairs) if w >> i & 1]; k = len(G); form, aut = canonical(n, G)
        res.append((k, form, aut, partitions_into(n, G, f[k]), partitions_into(n, G, f[k] - 1)))
    return res

def main():
    t0 = time.time(); rows = {}
    for l in open(sys.argv[1], encoding="utf-8"):
        if l.startswith("n="): r = list(map(int, re.findall(r"=(\d+)", l))); n = r[0]; rows[r[1]] = r[2:]
    m = n * (n - 1) // 2; q = n * n // 4; f = {k: r[0] for k, r in rows.items()}
    M = [w for w in (int(l.split()[0]) for l in open(sys.argv[2])) if w.bit_count() > q]
    forms = defaultdict(set); classes = Counter(); total = Counter(); attained = Counter(); over = Counter()
    with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 4) as p:
        for res in p.imap_unordered(chunk, [(n, M[i::400], f) for i in range(400)]):
            for k, form, aut, fits, fewer in res:
                forms[k].add(form); classes[k] += 1; total[k] += math.factorial(n) // aut; over[k] += not fits
                if not fewer: attained[k] += math.factorial(n) // aut
    expected = count_classes(n); bad = 0
    for k in range(q + 1, m + 1):
        ok = (len(forms[k]) == classes[k] == expected[k] and total[k] == math.comb(m, k) == rows[k][2]
              and not over[k] and attained[k] == rows[k][1])
        bad += not ok; print(f"n={n} k={k} f={f[k]} classes={classes[k]} attained={attained[k]} {'ok' if ok else 'WRONG'}")
    print(f"{'ALL OK' if not bad else str(bad) + ' WRONG ROWS'}: {len(M)} classes, {time.time() - t0:.0f} s"); return bool(bad)

if __name__ == "__main__": sys.exit(main())
