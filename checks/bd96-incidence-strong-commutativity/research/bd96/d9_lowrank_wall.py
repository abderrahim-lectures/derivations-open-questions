#!/usr/bin/env python3
"""Exact F3 D9 low-rank plane configurations showing the T4 argument wall."""
import sys
from collections import Counter
from itertools import combinations, product
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from spectrum_incidence import Incidence
from rank_locus import CASES, canonical_quotient_elements, rank
from lowrank_config import line_key


def main():
    p = 3
    for case in ("D9a", "D9b", "D9c"):
        A = Incidence(p, 4, CASES[case])
        ranks = {q: rank(A, q) for q in canonical_quotient_elements(A)}
        print("CASE", case)
        for c in [c for c in A.strict if A.is_cover(c)]:
            x, y = c
            lines = {}
            for q, r in ranks.items():
                if (q[A.diag[x]] - q[A.diag[y]]) % p:
                    continue
                if any(q) and r <= 2:
                    lines[line_key(q, p)] = r
            keys = list(lines)
            patterns = Counter()
            for i, j in combinations(range(len(keys)), 2):
                u, v = keys[i], keys[j]
                elems = set()
                for a, b in product(range(p), repeat=2):
                    elems.add(tuple((a*u[k] + b*v[k]) % p for k in range(A.N)))
                low = {}
                for q in elems:
                    r = ranks[q]
                    if any(q) and r <= 2:
                        low[line_key(q, p)] = r
                patterns[tuple(sorted(Counter(low.values()).items()))] += 1
            good = patterns[((2, 2),)]
            print(" cover", c, "low_lines", len(keys),
                  "plane_patterns", dict(sorted(patterns.items(), key=str)),
                  "planes_with_exactly_two_rank2_lines_and_no_rank1", good)


if __name__ == "__main__":
    main()
