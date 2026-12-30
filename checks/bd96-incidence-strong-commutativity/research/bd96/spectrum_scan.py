#!/usr/bin/env python3
"""Exact centralizer-spectrum scan of possible phi(D), with shift/inner test.

This does NOT enumerate phi and does NOT by itself construct a counterexample.
It tests a necessary condition and whether the resulting subspace E can be
normalized by every bijective strong shift and every inner automorphism.
"""
import argparse
import json
import time
from collections import Counter
from itertools import product
from spectrum_incidence import Incidence, all_subspaces, elements, rref

POSETS = {
    "T2": (2, [(0, 1)]),
    "T3": (3, [(0, 1), (1, 2)]),
    "V": (3, [(0, 1), (0, 2)]),
    "Lambda": (3, [(1, 0), (2, 0)]),
    "T4": (4, [(0, 1), (1, 2), (2, 3)]),
    "V4": (4, [(0, 1), (0, 2), (0, 3)]),
    "Lambda4": (4, [(1, 0), (2, 0), (3, 0)]),
    "N4": (4, [(0, 1), (2, 1), (2, 3)]),
    "N4dual": (4, [(1, 0), (1, 2), (3, 2)]),
    "P4a": (4, [(0, 1), (0, 2), (0, 3), (1, 2)]),
    "Crown22": (4, [(0, 2), (0, 3), (1, 2), (1, 3)]),
}


def spectrum(A, basis, cache):
    return tuple(sorted(cache[a] for a in elements(basis, A.p, A.N)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("poset", choices=sorted(POSETS))
    ap.add_argument("p", type=int, choices=[2, 3])
    ap.add_argument("--output", required=True)
    ap.add_argument("--skip-normalization", action="store_true")
    args = ap.parse_args()
    start = time.time()
    n, rels = POSETS[args.poset]
    A = Incidence(args.p, n, rels)
    print(f"{args.poset} over F_{args.p}: n={n}, dim={A.N}", flush=True)
    all_elements = list(elements(tuple(A.basis), A.p, A.N))
    cache = {}
    for i, a in enumerate(all_elements):
        cache[a] = A.centralizer_dim(a)
        if (i + 1) % 100 == 0:
            print(f"  centralizers {i + 1}/{len(all_elements)}", flush=True)
    target_spectrum = spectrum(A, A.D, cache)
    print("  D spectrum", dict(Counter(target_spectrum)), flush=True)

    candidates = []
    abelian = 0
    self_centralizing = 0
    for i, E in enumerate(all_subspaces(A.p, A.N, n)):
        if any(any(A.comm(a, b)) for i, a in enumerate(E) for b in E[i + 1:]):
            continue
        abelian += 1
        cdim = A.N - len(rref(A.centralizer_rows(E), A.p, A.N))
        if cdim != n:
            continue
        self_centralizing += 1
        if spectrum(A, E, cache) != target_spectrum:
            continue
        candidates.append(E)
        print("  spectrum candidate", E, flush=True)
    print(f"  abelian={abelian}, self-centralizing={self_centralizing}, "
          f"spectrum candidates={len(candidates)}", flush=True)

    result = {
        "poset": args.poset, "field": f"F_{args.p}", "n": n, "dim": A.N,
        "relations": A.rel, "D_spectrum": dict(Counter(target_spectrum)),
        "abelian_subspaces": abelian,
        "self_centralizing_subspaces": self_centralizing,
        "spectrum_candidates": [list(map(list, E)) for E in candidates],
        "normalization": None,
    }
    if not args.skip_normalization:
        shift_basis, nv = A.shift_space()
        shifts = []
        for coeff in product(range(A.p), repeat=len(shift_basis)):
            alpha = A.alpha_from_coordinates(coeff, shift_basis)
            if A.shift_is_bijective_strong(alpha):
                shifts.append((coeff, alpha))
        print(f"  bijective strong shifts={len(shifts)} (equation space dim "
              f"{len(shift_basis)}/{nv})", flush=True)
        conjugates = {}
        units = list(A.units())
        for u in units:
            images = A.inner_images(u)
            Eu = rref([A.apply_linear_images(images, d) for d in A.D], A.p, A.N)
            conjugates.setdefault(Eu, u)
        print(f"  units={len(units)}, distinct inner conjugates of D="
              f"{len(conjugates)}", flush=True)
        normalizable = []
        blocked = []
        witnesses = {}
        for E in candidates:
            found = None
            shifted_spaces = set()
            for coeff, alpha in shifts:
                Es = rref([A.apply_shift(alpha, e) for e in E], A.p, A.N)
                if Es in shifted_spaces:
                    continue
                shifted_spaces.add(Es)
                if Es in conjugates:
                    found = (coeff, conjugates[Es], Es)
                    break
            if found is None:
                blocked.append(E)
            else:
                normalizable.append(E)
                coeff, u, Es = found
                witnesses[str(E)] = {
                    "shift_coordinates": list(coeff),
                    "shift_basis": [list(b) for b in shift_basis],
                    "conjugating_unit_for_inverse_normalization": list(u),
                    "shifted_E": [list(row) for row in Es],
                }
        print(f"  normalizable={len(normalizable)}, blocked={len(blocked)}", flush=True)
        for E in blocked:
            print("  BLOCKED", E, flush=True)
        result["normalization"] = {
            "shift_equation_dim": len(shift_basis),
            "shift_variable_count": nv,
            "bijective_strong_shifts": len(shifts),
            "units": len(units),
            "distinct_inner_conjugates_D": len(conjugates),
            "normalizable_count": len(normalizable),
            "blocked_count": len(blocked),
            "blocked": [list(map(list, E)) for E in blocked],
            "witnesses": witnesses,
        }
    result["elapsed_seconds"] = time.time() - start
    with open(args.output, "w") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"  wrote {args.output}; elapsed {result['elapsed_seconds']:.3f}s", flush=True)


if __name__ == "__main__":
    main()
