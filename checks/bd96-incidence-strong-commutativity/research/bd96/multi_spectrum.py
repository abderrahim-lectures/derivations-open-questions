#!/usr/bin/env python3
"""Exhaustive small-poset scan of spectrum-compatible candidates for phi(D)."""
import argparse
import json
import time
from collections import Counter
from itertools import product
from spectrum_incidence import Incidence, all_subspaces, all_abelian_subspaces, elements, rref
from completion_scan import posets, completable


def scan(A, subspaces, do_normalization=True):
    p = A.p
    cache = {a: A.centralizer_dim(a) for a in elements(tuple(A.basis), p, A.N)}
    target = tuple(sorted(cache[d] for d in elements(A.D, p, A.N)))
    abelian = 0
    candidates = []
    for E in subspaces:
        if any(any(A.comm(a, b)) for i, a in enumerate(E) for b in E[i + 1:]):
            continue
        abelian += 1
        if A.N - len(rref(A.centralizer_rows(E), p, A.N)) != A.n:
            continue
        if tuple(sorted(cache[a] for a in elements(E, p, A.N))) != target:
            continue
        candidates.append(E)
    out = {
        "relations": A.rel, "dim": A.N, "abelian": abelian,
        "candidates": len(candidates), "blocked": [], "bad_radical_candidates": [],
    }
    for E in candidates:
        bad = []
        for a in elements(E, p, A.N):
            r = tuple(a[k] if k in A.rad else 0 for k in range(A.N))
            if not completable(A, r, p):
                bad.append(a)
        if bad:
            out["bad_radical_candidates"].append({"E": E, "bad": bad})
    if not do_normalization:
        return out
    shift_basis, nv = A.shift_space()
    shifts = []
    for coeff in product(range(p), repeat=len(shift_basis)):
        alpha = A.alpha_from_coordinates(coeff, shift_basis)
        if A.shift_is_bijective_strong(alpha):
            shifts.append(alpha)
    conjugates = set()
    for u in A.units():
        images = A.inner_images(u)
        conjugates.add(rref([A.apply_linear_images(images, d) for d in A.D], p, A.N))
    normalizable = 0
    for E in candidates:
        found = False
        seen = set()
        for alpha in shifts:
            Es = rref([A.apply_shift(alpha, e) for e in E], p, A.N)
            if Es in seen:
                continue
            seen.add(Es)
            if Es in conjugates:
                found = True
                break
        if found:
            normalizable += 1
        else:
            out["blocked"].append(E)
    out.update({
        "shift_equation_dim": len(shift_basis), "shift_variables": nv,
        "shifts": len(shifts), "units": sum(1 for _ in A.units()),
        "inner_conjugates_D": len(conjugates), "normalizable": normalizable,
    })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("p", type=int, choices=[2, 3])
    ap.add_argument("dim", type=int)
    ap.add_argument("--output", required=True)
    ap.add_argument("--skip-normalization", action="store_true")
    args = ap.parse_args()
    start = time.time()
    relations = [r for r in posets(args.n) if len(r) + args.n == args.dim]
    print("connected labeled posets", len(relations), flush=True)
    rows = []
    for i, rel in enumerate(relations):
        A = Incidence(args.p, args.n, rel)
        subspaces = all_abelian_subspaces(A, args.n)
        row = scan(A, subspaces, not args.skip_normalization)
        rows.append(row)
        print(i + 1, "/", len(relations), "dim", A.N, "abelian", row["abelian"],
              "candidates", row["candidates"], "blocked", len(row["blocked"]),
              "bad", len(row["bad_radical_candidates"]), flush=True)
    summary = {
        "n": args.n, "p": args.p, "dim": args.dim,
        "poset_count": len(rows),
        "candidate_count": sum(r["candidates"] for r in rows),
        "blocked_count": sum(len(r["blocked"]) for r in rows),
        "bad_radical_candidate_count": sum(len(r["bad_radical_candidates"]) for r in rows),
        "elapsed_seconds": time.time() - start,
        "rows": rows,
    }
    with open(args.output, "w") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "rows"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
