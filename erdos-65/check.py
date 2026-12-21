"""Independent check of extend.c (problem 65); no shared code.
  python check.py all N TABLE       N <= 8: generates ALL graphs on N vertices, finds their cycles by walking the paths, and compares
                                    the minimum, the number of minimisers and the number of graphs built in every row.
  python check.py minima N TABLE MINIMA [I/T]   (I/T: only part I of T of the rows) recomputes s for each stored minimiser, checks
                                    the edges, that no two are isomorphic, and that the one with m = k(n-k) is K_{k,n-k}."""
import re, sys
from functools import lru_cache
from fractions import Fraction
from itertools import permutations, product

def cycles(adj):
    n = len(adj); found = set()
    def walk(start, v, seen, l):
        for w in adj[v]:
            if w == start and l >= 3: found.add(l)
            elif w > start and w not in seen: walk(start, w, seen | {w}, l + 1)
    for v in range(n): walk(v, v, frozenset([v]), 1)
    return found
def cycles_dp(adj):
    """The same by layers of (used vertices, end), for dense graphs, which have too many paths to walk one by one."""
    n = len(adj); M = [sum(1 << w for w in a) for a in adj]; found = set()
    for start in range(n):
        layer = {1 << start: 1 << start}
        for l in range(1, n + 1):
            nxt = {}
            for used, ends in layer.items():
                if l >= 3 and ends & M[start]: found.add(l)
                for v in range(start, n):
                    if ends >> v & 1:
                        free = M[v] & ~used & ~((1 << start) - 1)
                        while free: w = free & -free; free ^= w; nxt[used | w] = nxt.get(used | w, 0) | w
            layer = nxt
    return found
def s(adj):
    dense = len(adj) > 12 and sum(map(len, adj)) > 60
    return sum((Fraction(1, l) for l in (cycles_dp if dense else cycles)(adj)), Fraction(0))
def colours(adj): return _colours(tuple(map(frozenset, adj)))
@lru_cache(None)
def _colours(adj):
    c = [0] * len(adj)
    for _ in adj:
        f = [(c[v], tuple(sorted(c[w] for w in adj[v]))) for v in range(len(adj))]
        o = {x: i for i, x in enumerate(sorted(set(f)))}; d = [o[x] for x in f]
        if len(o) == len(set(c)): return d
        c = d
    return c
def form(adj):
    """The least edge list over the labellings that respect the colours."""
    c = colours(adj); n = len(adj)
    cells = [[v for v in range(n) if c[v] == k] for k in sorted(set(c))]; best = None
    for o in product(*map(permutations, cells)):
        place = {v: i for i, v in enumerate(x for p in o for x in p)}
        e = sorted((min(place[a], place[b]), max(place[a], place[b])) for a in range(n) for b in adj[a] if a < b)
        if best is None or e < best: best = e
    return tuple(best)
def isomorphic(A, B):
    ca, cb = colours(A), colours(B)
    if sorted(ca) != sorted(cb): return False
    n = len(A); f = {}
    def place_from(v):
        if v == n: return True
        for w in range(n):
            if w not in f.values() and ca[v] == cb[w] and all((u in A[v]) == (f[u] in B[w]) for u in range(v)):
                f[v] = w
                if place_from(v + 1): return True
                del f[v]
        return False
    return place_from(0)
def fingerprint(A):
    """Equal for isomorphic graphs: the colours and the colour pairs of the edges."""
    c = colours(A); return tuple(sorted(c)), tuple(sorted((c[a], c[b]) for a in range(len(A)) for b in A[a]))
def all_distinct(L):
    g = {}
    for A in L: g.setdefault(fingerprint(A), []).append(A)
    return not any(isomorphic(q[i], q[j]) for q in g.values() for i in range(len(q)) for j in range(i))
def table(f, n):
    return {int(m): (Fraction(int(a), 360360), int(c), int(t), Fraction(int(b), 360360)) for m, a, c, b, t in
            re.findall(rf"n={n} m=(\d+) min=(\d+) classes=(\d+) B=(\d+) built=(\d+)", open(f, encoding="utf-8").read())}

mode, n = sys.argv[1], int(sys.argv[2]); T = table(sys.argv[3], n)
assert sorted(T) == list(range(n, n * n // 4 + 1))
for m in T:                                               # B recomputed
    k = next(k for k in range(1, n) if k * (n - k) >= m); assert T[m][3] == sum(Fraction(1, 2 * j) for j in range(2, k + 1))
if mode == "all":
    G = {()}
    for v in range(1, n):
        N = set()
        for g in G:
            for x in range(1 << v):
                a = [set() for _ in range(v + 1)]
                for i, j in list(g) + [(i, v) for i in range(v) if x >> i & 1]: a[i].add(j); a[j].add(i)
                # the new vertex may be assumed to have minimum degree
                if min(map(len, a)) == len(a[v]): N.add(tuple(tuple(sorted(q)) for q in a))
        G = {form([set(q) for q in a]) for a in N}
    print(f"{len(G)} graphs on {n} vertices"); rows = {}
    for g in G:
        a = [set() for _ in range(n)]
        for i, j in g: a[i].add(j); a[j].add(i)
        rows.setdefault(len(g), []).append(s(a))
    for m, (mi, c, t, B) in T.items():
        p = rows[m]; assert (min(p), p.count(min(p)), sum(x <= B for x in p)) == (mi, c, t), m
    print("identical table")
else:
    rows = {}; I, P = map(int, (sys.argv[5] if len(sys.argv) > 5 else "0/1").split("/"))
    for l in open(sys.argv[4]):
        m, x, high, low = map(int, l.split())
        if m % P != I: continue
        g = high << 64 | low; a = [set() for _ in range(n)]
        for j in range(n):
            for i in range(j):
                if g >> (j * (j - 1) // 2 + i) & 1: a[i].add(j); a[j].add(i)
        assert sum(map(len, a)) == 2 * m and s(a) == Fraction(x, 360360) == T[m][0]; rows.setdefault(m, []).append(a)
    for m, (mi, c, t, B) in T.items():
        if m % P != I: continue
        assert len(rows[m]) == c and all_distinct(rows[m])
    for k in range(2, n // 2 + 1):
        K = [set(range(k, n)) if v < k else set(range(k)) for v in range(n)]; e = k * (n - k); assert T[e][1] == 1 and (e % P != I or isomorphic(rows[k * (n - k)][0], K))
        for m in T:                                       # stronger form: more than (k-1)(n-k+1) edges
            if k >= 3 and m > (k - 1) * (n - k + 1): assert T[m][0] >= sum(Fraction(1, 2 * j) for j in range(2, k + 1))
    print(f"n={n} part {I}/{P}: {sum(map(len, rows.values()))} minimisers correct; K_(k,n-k) unique for k = 2..{n//2}; stronger form holds for k >= 3")
