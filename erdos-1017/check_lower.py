"""Lower bounds: the witness of each row needs exactly f(n,k) cliques, by integer programming (HiGHS).
Usage: python check_lower.py TABLE.txt [PROCESSES]      (pip install scipy)"""
import itertools, re, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

def minimum(n, edges):
    """Least number of cliques partitioning the edges (exact cover as an integer program)."""
    if not edges: return 0
    pos = {a: i for i, a in enumerate(edges)}; col = []
    for t in range(2, n + 1):
        for s in itertools.combinations(range(n), t):
            p = list(itertools.combinations(s, 2))
            if all(a in pos for a in p): col.append([pos[a] for a in p])
    M = np.zeros((len(edges), len(col)))
    for j, c in enumerate(col): M[c, j] = 1
    r = milp(np.ones(len(col)), constraints=LinearConstraint(M, 1, 1), bounds=Bounds(0, 1), integrality=np.ones(len(col)))
    return round(r.fun) if r.status == 0 else None

def row(l):
    d = dict(re.findall(r"(\w+)=(\d+)", l)); n, k, f, w = (int(d[x]) for x in ("n", "k", "f", "witness")); t = time.time()
    G = [a for i, a in enumerate((i, j) for j in range(n) for i in range(j)) if w >> i & 1]
    c = minimum(n, G); return n, k, f, c, len(G) == k and c == f, time.time() - t

if __name__ == "__main__":
    L = [l for l in open(sys.argv[1], encoding="utf-8") if l.startswith("n=")]; bad = 0
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 3) as p:
        for n, k, f, c, ok, s in p.imap_unordered(row, L[::-1]):
            bad += not ok; print(f"n={n} k={k} f={f} minimum={c} {'ok' if ok else 'WRONG'} {s:.1f} s", flush=True)
    print("ALL OK" if not bad else f"{bad} WRONG ROWS"); sys.exit(bool(bad))
