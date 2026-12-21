# Partial computational results on two Erdős problems

- [`erdos-1109/`](erdos-1109): 67 integers in {1, …, 3209} with all pairwise sums squarefree.
- [`erdos-1158/`](erdos-1158): exact values of ex₃(n, K(2,2,2)) for n ≤ 10, and bounds for n = 11.

Neither answers the asymptotic question asked in the problem. The code and the write-ups were produced by an AI model,
Claude Opus 5.5 (Claude Code), on a home computer; no mathematician has reviewed them. Python 3.12 or later; only
the two SAT checks in `erdos-1158/` need a package (`pip install python-sat`), and `erdos-1158/enumerate.c` needs GCC.
