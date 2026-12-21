"""Checks the values for Erdős problem 563 without using anything from extend.c. Needs python-sat and networkx.
  check.py good FILE s m t n              every graph in FILE is good (lower bound), by brute force
  check.py examples FILE                  the same for a file of lines "k m p matrix", with s = t = k and n = m
  check.py impossible s m t n p [PROCS]   no graph on p vertices is good (upper bound): every good graph contains a good graph on
      7 vertices, so each of those in the Read-Wilson atlas is completed with SAT (minicard). If s = t and m = n, the base is taken to be
      the most unbalanced set of 7 vertices and, swapping colours if needed, it has e <= 10 edges: then every set of 7 vertices has
      between e and 21 - e edges."""
import sys, time
from itertools import combinations
from multiprocessing import Pool

def good(p, A, s, m, t, n):
    return (all(sum((a, b) in A for a, b in combinations(S, 2)) < m for S in combinations(range(p), s)) and
            all(sum((a, b) not in A for a, b in combinations(S, 2)) < n for S in combinations(range(p), t)))

def complete(arg):
    A, s, m, t, n, p = arg
    from pysat.solvers import Solver
    v = {e: i + 1 for i, e in enumerate(combinations(range(p), 2))}
    with Solver("minicard") as S:
        for K in combinations(range(p), s):
            S.add_atmost([v[e] for e in combinations(K, 2)], m - 1)
        for K in combinations(range(p), t):
            S.add_atmost([-v[e] for e in combinations(K, 2)], n - 1)
        if (s, m) == (t, n):
            for K in combinations(range(p), 7):
                L = [v[e] for e in combinations(K, 2)]
                S.add_atmost(L, 21 - len(A)); S.add_atmost([-x for x in L], 21 - len(A))
        for e in combinations(range(7), 2):
            S.add_clause([v[e] if e in A else -v[e]])
        # the new vertices are interchangeable: their neighbourhoods among the 7 fixed ones, read as numbers, are non-decreasing
        top = len(v)
        for x in range(7, p - 1):
            ig = None                                   # ig: equal so far
            for a in range(7):
                u, w = v[a, x], v[a, x + 1]
                S.add_clause([-u, w] + ([-ig] if ig else []))
                top += 1
                S.add_clause([top, u, w] + ([-ig] if ig else [])); S.add_clause([top, -u, -w] + ([-ig] if ig else []))
                ig = top
        return S.solve()

if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "good":
        q = list(map(int, sys.argv[3:7])); tot = 0
        for l in open(sys.argv[2]):
            p, b = l.split(); p = int(p)
            A = {(i, j) for j in range(1, p) for i in range(j) if b[j * (j - 1) // 2 + i] == "1"}
            assert good(p, A, *q), l
            tot += 1
        print(f"R{tuple(q)} > {p}: {tot} graphs on {p} vertices, all good")
    elif sys.argv[1] == "examples":
        for l in open(sys.argv[2]):
            if l[0] == "#": continue
            k, m, p, b = l.split(); k, m, p = int(k), int(m), int(p)
            A = {(i, j) for j in range(1, p) for i in range(j) if b[j * (j - 1) // 2 + i] == "1"}
            assert len(b) == p * (p - 1) // 2 and good(p, A, k, m, k, m), l
            print(f"R({k},{m};{k},{m}) > {p}")
    else:
        import networkx as nx
        s, m, t, n, p = map(int, sys.argv[2:7])
        bases = []
        for G in nx.graph_atlas_g():
            if len(G) != 7: continue
            A = {tuple(sorted(e)) for e in G.edges()}
            if (s, m) == (t, n) and len(A) > 10: continue    # swapping colours: 10 edges or fewer out of 21 are enough
            if good(7, A, s, m, t, n): bases.append((A, s, m, t, n, p))
        with Pool(int(sys.argv[7]) if len(sys.argv) > 7 else 2) as P:
            r = []
            for x in P.imap_unordered(complete, bases[::-1]):      # from the most balanced to the least
                r.append(x); print(f"  {len(r)}/{len(bases)} {time.time() - t0:.0f} s", end="\r", file=sys.stderr, flush=True)
        assert bases
        print(f"R({s},{m};{t},{n}) {'<=' if not any(r) else '>'} {p}: {len(bases)} bases on 7 vertices, {sum(r)} can be completed, {time.time() - t0:.0f} s")
