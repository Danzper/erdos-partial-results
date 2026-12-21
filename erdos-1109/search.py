"""Tabu search for k integers in {1..N}, N as small as possible, with every sum a+b (a <= b) squarefree.

It is a clique problem on the graph "a+b is squarefree". Neither a+b nor 2a may be divisible by 4, so all elements are odd
and congruent modulo 4; residues 1 and 3 are searched separately. After each hit N drops below the maximum found.
Heuristic: finding nothing proves nothing. Standard library only.

  python search.py --size 67 --N 3568 --seconds 600 --seed 1
"""
import argparse
import json
import random
import time


def graph(n, residue):
    squarefree = bytearray([1]) * (2 * n + 1)
    q = 2
    while q * q <= 2 * n:
        for m in range(q * q, 2 * n + 1, q * q):
            squarefree[m] = 0
        q += 1
    v = [a for a in range(residue, n + 1, 4) if squarefree[2 * a]]
    adj = [sum(1 << j for j, b in enumerate(v) if j != i and squarefree[a + b]) for i, a in enumerate(v)]
    return v, adj


def pick(rng, chosen):
    """Index of a randomly chosen set bit."""
    k = rng.randrange(chosen.bit_length())
    high = chosen >> k
    if high:
        return k + (high & -high).bit_length() - 1
    return (chosen & -chosen).bit_length() - 1


def search(v, adj, size, deadline, rng, start=()):
    """Return (clique or None, largest size seen, steps)."""
    everything, c, tabu = (1 << len(v)) - 1, set(start), {}
    step = largest = stale = 0
    while True:
        step += 1
        if step % 256 == 0 and time.monotonic() > deadline:
            return None, largest, step
        # miss1: non-adjacent to at least one clique vertex; miss2: to at least two
        miss1 = miss2 = members = 0
        for i in c:
            missing = everything & ~adj[i]
            miss2 |= miss1 & missing
            miss1 |= missing
            members |= 1 << i
        if len(c) > largest:
            largest, stale = len(c), 0
        if len(c) >= size:
            return sorted(c), largest, step
        stale += 1
        banned = 0
        for i in [i for i, until in tabu.items() if until <= step]:
            del tabu[i]
        for i in tabu:
            banned |= 1 << i
        addable = everything & ~miss1 & ~members
        swaps = miss1 & ~miss2 & ~members & ~banned
        if addable:
            c.add(pick(rng, addable))
        elif swaps and stale % 4000:
            new = pick(rng, swaps)
            old = next(i for i in c if not adj[new] >> i & 1)
            c.remove(old)
            c.add(new)
            tabu[old] = step + 7 + rng.randrange(10)
        elif stale >= 40000:          # stuck: restart
            c, tabu, stale = {rng.randrange(len(v))}, {}, 0
        else:                              # shake: drop a few
            for i in rng.sample(sorted(c), min(len(c), 2 + rng.randrange(6))):
                c.remove(i)
                tabu[i] = step + 10


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--size", type=int, default=67)
    p.add_argument("--N", type=int, default=3568, help="largest element allowed")
    p.add_argument("--seconds", type=float, default=600)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--turn", type=float, default=20, help="seconds in a row on each residue")
    a = p.parse_args()
    rng, t0 = random.Random(a.seed), time.monotonic()
    deadline, n, steps, largest = t0 + a.seconds, a.N, 0, {1: 0, 3: 0}
    graphs = {r: graph(n, r) for r in (1, 3)}
    residue = 1 if a.seed % 2 else 3
    while time.monotonic() < deadline:
        v, adj = graphs[residue]
        found, m, k = search(v, adj, a.size, min(deadline, time.monotonic() + a.turn), rng)
        steps += k
        largest[residue] = max(largest[residue], m)
        if found:
            chosen = [v[i] for i in found]
            print(f"[{time.monotonic() - t0:.0f} s] {a.size} elements up to {max(chosen)} (residue {residue})", flush=True)
            with open(f"found_{a.size}_{max(chosen)}.json", "w") as f:
                json.dump({"problem": 1109, "set": chosen}, f)
            n = max(chosen) - 1
            graphs, largest = {r: graph(n, r) for r in (1, 3)}, {1: 0, 3: 0}
        else:
            residue = 4 - residue
    print(f"end: no {a.size} elements up to {n}; largest seen {largest}; {steps} steps in {time.monotonic() - t0:.0f} s")


if __name__ == "__main__":
    main()
