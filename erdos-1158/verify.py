"""Check a witness for ex_3(n, K(2,2,2)): distinct triples of {1..n} containing no K(2,2,2).

  python verify.py witnesses/n9_54.json        exit code 0 if valid. Standard library only.

Literal definition: for all three pairwise disjoint pairs, not all 8 transversal triples are present.
"""
import itertools
import json
import sys


def main():
    with open(sys.argv[1], encoding="utf-8") as f:
        d = json.load(f)
    n, triples = d["n"], d["triples"]
    assert all(len(set(t)) == 3 and all(type(x) is int and 1 <= x <= n for x in t) for t in triples), "malformed triple"
    family = {frozenset(t) for t in triples}
    assert len(family) == len(triples), "repeated triple"
    copies = 0
    for p, q, r in itertools.combinations(list(itertools.combinations(range(1, n + 1), 2)), 3):
        if len({*p, *q, *r}) == 6:
            copies += 1
            if all(frozenset(t) in family for t in itertools.product(p, q, r)):
                sys.exit(f"INVALID: contains K(2,2,2) on the pairs {p}, {q}, {r}")
    print(f"VALID: ex_3({n}, K(2,2,2)) >= {len(family)}   ({copies} possible copies checked)")


if __name__ == "__main__":
    main()
