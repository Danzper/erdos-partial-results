# Erdős problem 1109: a 67-element set with squarefree sumset in {1, …, 3209}

**Result.** Let f(N) be the largest size of A ⊆ {1, …, N} such that every a + b with a, b ∈ A (including 2a) is squarefree. The explicit set below has 67 elements and maximum 3209. Hence f(3209) ≥ 67 and, for a(67) = min{N : f(N) = 67} (OEIS A392165),

3067 ≤ a(67) ≤ 3209.

**What was known.** a(66) = 3065 (OEIS A392165 b-file), which gives the lower bound because every element must be odd. The best upper bound we found was a(67) ≤ 3569 (Nguyen Trong Nhan, 21 November 2026, /submission/2wvfme).

**The set** (all elements are ≡ 1 mod 4):

53, 89, 133, 213, 329, 385, 413, 429, 493, 573, 609, 653, 689, 709, 753, 789, 869, 933, 953, 1033, 1069, 1113, 1193, 1205, 1229, 1249, 1285, 1373, 1393, 1409, 1473, 1529, 1553, 1589, 1609, 1653, 1689, 1733, 1769, 1853, 1905, 1913, 1933, 2013, 2069, 2093, 2149, 2185, 2229, 2273, 2373, 2453, 2473, 2509, 2553, 2589, 2633, 2669, 2689, 2913, 2969, 2993, 3005, 3049, 3129, 3173, 3209

**How to check it.** `python verify.py witness.json` tests all 67·68/2 = 2278 sums by trial division and by a sieve. It takes under a second and needs only the standard library.

**How it was found.** Any such set is a clique in the graph joining a and b when a + b is squarefree, and all its elements are odd and congruent mod 4. `search.py` runs a tabu search in each residue class and lowers N after each success.

**What is not claimed.** Minimality is not claimed: the search is heuristic and its failures prove nothing. The question whether f(N) ≤ N^{o(1)} is untouched.
