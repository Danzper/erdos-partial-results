"""Check a witness for Erdős problem 1109: k distinct integers in {1..N}, every a+b (a <= b) squarefree.

  python verify.py witness.json        exit code 0 if valid. Standard library only.

Two routes that share no code: trial division of each sum, and a sieve by squares.
"""
import json
import sys


def squarefree(m):
    q = 2
    while q * q <= m:
        if m % (q * q) == 0:
            return False
        q += 1
    return m > 0


def main():
    with open(sys.argv[1], encoding="utf-8") as f:
        a = json.load(f)["set"]
    assert all(type(x) is int and x >= 1 for x in a) and len(set(a)) == len(a), "not distinct positive integers"
    n, sums = max(a), [x + y for i, x in enumerate(a) for y in a[i:]]
    bad = [s for s in sums if not squarefree(s)]
    sieve = bytearray([1]) * (2 * n + 1)
    for q in range(2, int((2 * n) ** 0.5) + 1):
        for m in range(q * q, 2 * n + 1, q * q):
            sieve[m] = 0
    bad_sieve = [s for s in sums if not sieve[s]]
    print(f"{len(a)} elements, max {n}, {len(sums)} sums; not squarefree: {len(bad)} (trial division), {len(bad_sieve)} (sieve)")
    if bad or bad_sieve:
        sys.exit("INVALID")
    print(f"VALID: f({n}) >= {len(a)}")


if __name__ == "__main__":
    main()
