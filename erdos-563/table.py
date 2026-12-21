"""F(n,a) from R_e(k) = R(k,C-e; k,C-e), C = k(k-1)/2: F(n,a) = least k with R_{floor(a*C)}(k) > n.
Each R is given as an interval [low, high]; high = None: no upper bound used here. "x..?" means at least x."""
from fractions import Fraction as Q
R = {3: {0: (6, 6), 1: (3, 3)}, 4: {0: (18, 18), 1: (10, 10), 2: (6, 6)},
     5: {0: (43, 46), 1: (22, 22), 2: (14, 14), 3: (10, 10), 4: (6, 6)},            # published
     6: {3: (19, None), 4: (14, 14), 5: (10, 10), 6: (8, 8), 7: (6, 6)},            # this work from here on
     7: {6: (18, None), 7: (14, 14), 8: (11, 11), 9: (10, 10), 10: (7, 7)},
     8: {9: (18, None), 10: (15, 15), 11: (14, 14), 12: (11, 11), 13: (10, 10), 14: (8, 8)},
     9: {14: (16, None), 15: (14, 14), 16: (12, 12), 17: (10, 10), 18: (9, 9)},
     10: {20: (14, None), 21: (12, 12), 22: (10, 10)}, 11: {26: (14, None), 27: (11, 11)}, 12: {32: (14, None)}}
def r(k, a):
    C = k * (k - 1) // 2; e = a.numerator * C // a.denominator
    if k < 3: return (2, 2) if e == 0 else (k, k)                                     # k = 2: a single edge has one colour
    if e in R[k]: return R[k][e]
    j = min(R[k]); return (R[k][j][0], None)                                          # smaller e, larger R
cuts = sorted({Q(i, k * (k - 1) // 2) for k in range(3, 13) for i in range(k * (k - 1) // 2) if 2 * i < k * (k - 1) // 2} | {Q(1, 2)})
for n in range(6, 18):
    row = []
    for a, b in zip(cuts, cuts[1:]):
        low = high = None
        for k in range(2, 13):
            x, y = r(k, a)
            if low is None and (y is None or y > n): low = k
            if x > n: high = k; break
        s = str(low) if low == high else f"{low or '>12'}..{high or '?'}" if high or low else ">12"
        if row and row[-1][2] == s: row[-1][1] = b
        else: row.append([a, b, s])
    print(f"n={n}: " + "  ".join(f"[{a},{b}):{s}" for a, b, s in row))
