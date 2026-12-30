#!/usr/bin/env python3
"""Exact rank-locus exploration for small incidence algebras (BD-96)."""
import argparse
from collections import Counter
from itertools import product
import sys

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from spectrum_incidence import Incidence

CASES = {
    "T4a": [(0, 1), (0, 2), (0, 3), (1, 2)],
    "T4b": [(0, 1), (0, 2), (1, 2), (3, 2)],
    "D9a": [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)],
    "D9b": [(0, 1), (0, 2), (0, 3), (1, 2), (3, 2)],
    "D9c": [(0, 1), (0, 2), (1, 2), (3, 1), (3, 2)],
}


def canonical_quotient_elements(A):
    """One representative of each A/Z(A) class: diagonal coordinate 0 is zero."""
    free = [k for k in range(A.N) if k != A.diag[0]]
    for values in product(range(A.p), repeat=len(free)):
        q = [0] * A.N
        for k, value in zip(free, values):
            q[k] = value
        yield tuple(q)


def rank(A, q):
    return A.N - A.centralizer_dim(q)


def fmt(A, q):
    terms = []
    for k, value in enumerate(q):
        if value:
            terms.append(f"{value}*{A.rel[k]}")
    return " + ".join(terms) if terms else "0"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case", choices=CASES)
    ap.add_argument("p", type=int)
    ap.add_argument("--max-rank", type=int, default=1)
    args = ap.parse_args()
    A = Incidence(args.p, 4, CASES[args.case])
    counts = Counter()
    selected = []
    for q in canonical_quotient_elements(A):
        r = rank(A, q)
        counts[r] += 1
        if 0 < r <= args.max_rank:
            selected.append((r, q))
    print("case", args.case, "p", args.p, "relations", A.rel)
    print("rank counts on Q", dict(sorted(counts.items())))
    print("selected", len(selected))
    for r, q in selected:
        print("rank", r, fmt(A, q), "coords", q)


if __name__ == "__main__":
    main()
