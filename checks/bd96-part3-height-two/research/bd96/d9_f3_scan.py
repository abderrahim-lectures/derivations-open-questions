#!/usr/bin/env python3
"""Exact F_p census for the three remaining four-point height-two types
D9a, D9b, D9c (incidence dimension 9).

For each poset and field F_p (p=3 by default; p=2 is accepted for cross-checks)
we enumerate exactly:
  * every abelian 4-subspace E of A=I(X,F_p) that contains Z(A)=F_p*delta
    (every self-centralizing E of dimension 4 necessarily contains Z(A));
  * those E that are self-centralizing and have precisely the multiset of
    centralizer dimensions of D(X,F_p);
  * all bijective strong shifts S_alpha (alpha in the solution space of
    source equations (5)-(7), with (8) and (9) checked);
  * all units and the distinct inner conjugates of D;
and we test whether every candidate E is an inner conjugate of D (which
gives an immediate normalization with S_alpha = id).  When E is not an
inner conjugate, we solve the exact linear system
        (I + alpha)(E) subset D'   (D' an inner conjugate)
for alpha in the shift space and the 4x4 matrix of the image, and check
that the resulting alpha is a bijective strong shift.

All arithmetic is exact over F_p; no floating point or randomness is used.
"""
import argparse
import itertools
import json
import time
from collections import Counter, defaultdict

from spectrum_incidence import Incidence, rref, nullspace, solve, elements

CASES = {
    "D9a": [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)],
    "D9b": [(0, 1), (0, 2), (0, 3), (1, 2), (3, 2)],
    "D9c": [(0, 1), (0, 2), (1, 2), (3, 1), (3, 2)],
}


def isotropic_containing_Z(A):
    """All 4-dim abelian subspaces of A containing Z(A) (p prime).

    Quotient by Z(A) using a diagonal basis vector, then enumerate totally
    isotropic 3-subspaces of A/Z with respect to the vector-valued bracket.
    """
    p, N = A.p, A.N
    drop = A.diag[-1]
    keep = [k for k in range(N) if k != drop]
    d = len(keep)

    def lift(q):
        v = [0] * N
        for c, k in zip(q, keep):
            v[k] = c
        return tuple(v)

    def ad_rows(w):
        lw = lift(w)
        images = [A.comm(lw, A.basis[k]) for k in keep]
        return [[im[k] for im in images] for k in range(N)]

    # all lines of F_p^d in canonical RREF
    lines = []
    for piv in range(d):
        free = list(range(piv + 1, d))
        for vals in itertools.product(range(p), repeat=len(free)):
            r = [0] * d
            r[piv] = 1
            for c, v in zip(free, vals):
                r[c] = v
            lines.append(tuple(r))
    spaces = {(r,) for r in lines}
    for rank in range(1, 3):
        new = set()
        for E in spaces:
            rows = []
            for w in E:
                rows.extend(ad_rows(w))
            ker = nullspace(rows, p, d)
            for coeff in itertools.product(range(p), repeat=len(ker)):
                if not any(coeff):
                    continue
                v = [sum(c * k[j] for c, k in zip(coeff, ker)) % p
                     for j in range(d)]
                cand = rref(list(E) + [v], p, d)
                if len(cand) == rank + 1:
                    new.add(cand)
        spaces = new
    return keep, sorted(spaces)


def centralizer_dim_fast(A, a):
    images = [A.comm(a, b) for b in A.basis]
    rows = [[image[k] for image in images] for k in range(A.N)]
    return A.N - len(rref(rows, A.p, A.N))


def radical_projection(A, E):
    return rref([[a[k] for k in A.rad] for a in E], A.p, len(A.rad))


def run_case(name, rel, p):
    t0 = time.time()
    A = Incidence(p, 4, rel)
    N = A.N
    keep, iso = isotropic_containing_Z(A)
    delta = A.diagonal([1] * 4)

    def lift(q):
        v = [0] * N
        for c, k in zip(q, keep):
            v[k] = c
        return tuple(v)

    # centralizer-dimension cache over all |A| = p^N elements
    cache = {}
    for a in elements(tuple(A.basis), p, N):
        cache[a] = centralizer_dim_fast(A, a)
    target = tuple(sorted(cache[d] for d in elements(A.D, p, N)))

    self_centralizing = 0
    candidates = []
    for W in iso:
        E = rref([delta] + [lift(w) for w in W], p, N)
        if len(E) != 4:
            raise AssertionError("rank failure")
        if N - len(rref(A.centralizer_rows(E), p, N)) != 4:
            continue
        self_centralizing += 1
        if tuple(sorted(cache[a] for a in elements(E, p, N))) != target:
            continue
        candidates.append(E)

    # all bijective strong shifts from the exact solution space of (5)-(7)
    shift_basis, nv = A.shift_space()
    strong_shifts = 0
    for coeff in itertools.product(range(p), repeat=len(shift_basis)):
        alpha = A.alpha_from_coordinates(coeff, shift_basis)
        if A.shift_is_bijective_strong(alpha):
            strong_shifts += 1

    # all units and distinct inner conjugates of D
    units = list(A.units())
    conj_unit = {}
    for u in units:
        images = A.inner_images(u)
        E = rref([A.apply_linear_images(images, d) for d in A.D], p, N)
        conj_unit.setdefault(E, u)

    # local obstruction t_c(E)=0, u_c(E)!=0 on a non-bridge cover c
    covers = [(x, y) for (x, y) in A.strict if A.is_cover((x, y))]

    def is_bridge(c):
        x, y = c
        # c is a bridge of the comparability graph iff no path x->y
        # avoiding edge c exists.  Tiny graph: direct search.
        edges = [(a, b) for (a, b) in A.strict
                 if (a, b) != c and (b, a) != c]
        adj = defaultdict(set)
        for a, b in edges:
            adj[a].add(b)
            adj[b].add(a)
        seen = {x}
        stack = [x]
        while stack:
            z = stack.pop()
            for w in adj[z]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        return y not in seen

    non_bridges = [c for c in covers if not is_bridge(c)]

    def tv(a, x, y):
        return (a[A.idx[(x, x)]] - a[A.idx[(y, y)]]) % p

    def uv(a, x, y):
        return a[A.idx[(x, y)]] % p

    local_bad = 0
    for E in candidates:
        for x, y in non_bridges:
            if all(tv(e, x, y) == 0 for e in E) and \
               any(uv(e, x, y) != 0 for e in E):
                local_bad += 1
                break

    inner_candidates = [E for E in candidates if E in conj_unit]
    witnesses = {}
    for E in inner_candidates:
        witnesses[str(E)] = {
            "kind": "inner",
            "conjugating_unit_u_with_E_uDu^-1": list(conj_unit[E]),
            "psi_unit_for_D": list(A.inverse(conj_unit[E])),
        }

    # For non-inner candidates (none expected for D9a,b,c) solve the exact
    # linear system for a strong shift alpha with S_alpha(E) an inner
    # conjugate of D.
    extra = [E for E in candidates if E not in conj_unit]
    sb = shift_basis
    beta = []
    for t in range(len(sb)):
        e = [0] * len(sb)
        e[t] = 1
        alpha = A.alpha_from_coordinates(e, sb)
        beta.append(alpha)

    def find_shift_witness(E):
        key = radical_projection(A, E)
        for Dp, u in conj_unit.items():
            if radical_projection(A, Dp) != key:
                continue
            nunk = len(sb) + 16
            V = [[None] * len(sb) for _ in range(4)]
            for i in range(4):
                for t in range(len(sb)):
                    vec = [0] * N
                    for r in range(N):
                        coef = E[i][r]
                        if coef:
                            for k in range(N):
                                vec[k] = (vec[k] + coef * beta[t][r][k]) % p
                    V[i][t] = vec
            rows = []
            rhs = []
            for i in range(4):
                for k in range(N):
                    row = [0] * nunk
                    for t in range(len(sb)):
                        row[t] = V[i][t][k] % p
                    for j in range(4):
                        row[len(sb) + j * 4 + i] = (-Dp[j][k]) % p
                    rows.append(row)
                    rhs.append((-E[i][k]) % p)
            sol = solve(rows, rhs, p, nunk)
            if sol is None:
                continue
            ker = nullspace(rows, p, nunk)
            for coeff in itertools.product(range(p), repeat=len(ker)):
                x = [(sol[j] + sum(c * k[j] for c, k in zip(coeff, ker))) % p
                     for j in range(nunk)]
                alpha = A.alpha_from_coordinates(x[:len(sb)], sb)
                if A.shift_is_bijective_strong(alpha):
                    return {
                        "kind": "shift_then_inner",
                        "shift_coordinates": list(x[:len(sb)]),
                        "shift_basis": [list(row) for row in sb],
                        "Dp_basis": [list(row) for row in Dp],
                        "conjugating_unit_u_with_Dp_uDu^-1": list(u),
                        "psi_unit_for_D": list(A.inverse(u)),
                    }
        return None

    for E in extra:
        w = find_shift_witness(E)
        if w is not None:
            witnesses[str(E)] = w

    rec = {
        "poset": name,
        "relations": [list(r) for r in A.rel],
        "strict_relations": [list(r) for r in A.strict],
        "field": f"F_{p}",
        "dim": N,
        "abelian_4_spaces_containing_Z": len(iso),
        "self_centralizing": self_centralizing,
        "D_centralizer_spectrum": {str(k): v for k, v in
                                   sorted(Counter(target).items())},
        "candidates": len(candidates),
        "candidates_detail": [[list(row) for row in E] for E in candidates],
        "covers": [list(c) for c in covers],
        "non_bridge_covers": [list(c) for c in non_bridges],
        "local_obstruction_candidates": local_bad,
        "shift_equation_dim": len(shift_basis),
        "shift_variable_count": nv,
        "bijective_strong_shifts": strong_shifts,
        "units": len(units),
        "distinct_inner_conjugates_D": len(conj_unit),
        "inner_conjugate_candidates": len(inner_candidates),
        "non_inner_candidates": len(extra),
        "normalizable": len(witnesses),
        "blocked": [list(map(list, E)) for E in candidates
                    if str(E) not in witnesses],
        "witnesses": witnesses,
        "elapsed_seconds": round(time.time() - t0, 3),
    }
    print(name, "p", p, "isoZ", len(iso), "selfcent", self_centralizing,
          "cands", len(candidates), "strong_shifts", strong_shifts,
          "units", len(units), "conj", len(conj_unit),
          "inner_cands", len(inner_candidates), "normalizable", len(witnesses),
          "blocked", len(rec["blocked"]), "sec", rec["elapsed_seconds"],
          flush=True)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=3, choices=[2, 3, 5, 7])
    ap.add_argument("--prefix", default=None,
                    help="write <prefix>-D9a.json etc")
    ap.add_argument("--output", default=None,
                    help="write a single combined JSON")
    args = ap.parse_args()
    out = {}
    for name, rel in CASES.items():
        rec = run_case(name, rel, args.p)
        out[name] = rec
        if args.prefix:
            with open(f"{args.prefix}-{name}.json", "w") as f:
                json.dump(rec, f, indent=2)
                f.write("\n")
    if args.output:
        with open(args.output, "w") as f:
            json.dump(out, f, indent=2)
            f.write("\n")


if __name__ == "__main__":
    main()
