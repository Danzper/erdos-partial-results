"""Merges the parts of `extend ten`, `extend eleven` or `certify` and checks that no labelled graph is missing: for each k the
weights must add up to L C(n(n-1)/2, k), with L = 2520 (n = 10) or 27720 (n = 11, modulo 2^64).

Usage: python merge.py N PART.txt [PART.txt ...]      (prints the table, or only the verdict for the parts of certify)
"""
import math, re, sys
n = int(sys.argv[1]); m = n * (n - 1) // 2; L = {10: 2520, 11: 27720}[n]
T = {k: [0, 0, 0, 0] for k in range(n * n // 4 + 1, m + 1)}; bad = 0; table = False
for a in sys.argv[2:]:
    for l in open(a, encoding="utf-8"):
        if l.startswith("NO PARTITION"): bad += 1; print(l.strip())
        d = {x: int(y) for x, y in re.findall(r"(\w+)=(\d+)", l)}
        if l.startswith(f"n={n} "):
            table = True; t = T[d["k"]]; t[2] += d[f"of{L}"]; w = d["witness"] | d.get("last", 0) << 45
            if d["f"] > t[0]: t[0], t[1], t[3] = d["f"], d[f"attained{L}"], w
            elif d["f"] == t[0]: t[1] += d[f"attained{L}"]
        elif l.startswith("k="): T[d["k"]][2] += d["weight"]
for k, (f, v, total, w) in T.items():
    ok = total % 2**64 == L * math.comb(m, k) % 2**64 and v % L == 0 and (not table or w.bit_count() == k); bad += not ok
    if table or not ok: print(f"n={n} k={k} f={f} attained={v // L} of={math.comb(m, k)} witness={w}{'' if ok else ' WRONG'}")
print("weights complete" if not bad else f"{bad} PROBLEMS"); sys.exit(bool(bad))
