#!/usr/bin/env python3
"""Exhaustive exact BD-96 check for the 3-point V poset over F_2.

Points are a=0 < b=1 and a=0 < c=2. Basis order is
(e_a, e_ab, e_ac, e_b, e_c).  Candidate basis images are restricted by the
necessary centralizer-dimension invariant, not by a blind GL(5,2) search.
Every surviving map is checked on every pair of the 32 algebra elements.
Every shift satisfying the paper's equations is checked again directly, and
all four units are exhausted when seeking a diagonalizing normalization.
"""
from itertools import product
from collections import Counter
import json

P = 2
REL = ((0, 0), (0, 1), (0, 2), (1, 1), (2, 2))
NAMES = ("ea", "eab", "eac", "eb", "ec")
IDX = {xy: i for i, xy in enumerate(REL)}
D = len(REL)
DIAG = (0, 3, 4)
RAD = (1, 2)
ELTS = list(product(range(P), repeat=D))
ZERO = (0,) * D
DELTA = tuple(int(i in DIAG) for i in range(D))


def add(a, b):
    return tuple((x + y) % P for x, y in zip(a, b))


def sub(a, b):
    return tuple((x - y) % P for x, y in zip(a, b))


def scale(c, a):
    return tuple(c * x % P for x in a)


def mul(a, b):
    out = [0] * D
    for i, (x, y) in enumerate(REL):
        if not a[i]:
            continue
        for j, (u, v) in enumerate(REL):
            if b[j] and y == u:
                k = IDX[(x, v)]
                out[k] = (out[k] + a[i] * b[j]) % P
    return tuple(out)


def comm(a, b):
    return sub(mul(a, b), mul(b, a))


def apply(cols, a):
    out = ZERO
    for c, b in zip(a, cols):
        if c:
            out = add(out, scale(c, b))
    return out


def rank(cols):
    rows = [[cols[c][r] for c in range(D)] for r in range(D)]
    r = 0
    for c in range(D):
        pivot = next((i for i in range(r, D) if rows[i][c]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        for i in range(D):
            if i != r and rows[i][c]:
                rows[i] = [(x - y) % P for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def centralizer_dim(a, basis):
    # Columns of x -> [x,a].
    cols = [comm(b, a) for b in basis]
    rows = [[cols[j][i] for j in range(D)] for i in range(D)]
    return D - rank(rows)


BASIS = tuple(tuple(int(i == j) for i in range(D)) for j in range(D))
CDIM = {a: centralizer_dim(a, BASIS) for a in ELTS}
COMM_ZERO = [[comm(a, b) == ZERO for b in ELTS] for a in ELTS]
ELT_INDEX = {a: i for i, a in enumerate(ELTS)}


def is_strong(cols):
    images = [apply(cols, a) for a in ELTS]
    for i, a in enumerate(ELTS):
        for j, b in enumerate(ELTS):
            if COMM_ZERO[i][j] != (comm(images[i], images[j]) == ZERO):
                return False
    return True


def alpha_apply(alpha, a):
    # alpha is a 3 by 5 matrix, with rows indexed by DIAG.
    out = [0] * D
    for row, k in enumerate(DIAG):
        out[k] = sum(alpha[row][j] * a[j] for j in range(D)) % P
    return tuple(out)


def shift_columns(alpha):
    cols = []
    for j in range(D):
        b = list(BASIS[j])
        aa = alpha_apply(alpha, BASIS[j])
        for k in DIAG:
            b[k] = (b[k] + aa[k]) % P
        cols.append(tuple(b))
    return tuple(cols)


def source_equations(alpha):
    av = {j: alpha_apply(alpha, BASIS[j]) for j in range(D)}
    # (5): distinct radical basis vectors.
    for i in RAD:
        for j in RAD:
            if i != j and comm(av[i], BASIS[j]) != ZERO:
                return False
    # (6): z outside the endpoints; all radical intervals here have length 1.
    endpoints = {1: (0, 3), 2: (0, 4)}
    for j in RAD:
        for z in DIAG:
            if z not in endpoints[j] and comm(av[z], BASIS[j]) != ZERO:
                return False
    # (7), (8): the two cover relations.
    for j, (x, y) in endpoints.items():
        left = comm(av[x], BASIS[j])
        if left != comm(BASIS[j], av[y]):
            return False
        if left == BASIS[j]:  # -e_xy = e_xy in characteristic 2
            return False
    # (9)
    adelta = alpha_apply(alpha, DELTA)
    if adelta == DELTA:  # -delta = delta in characteristic 2
        return False
    return True


def inner_columns(u):
    uinv = next(v for v in ELTS if mul(u, v) == DELTA)
    return tuple(mul(mul(u, b), uinv) for b in BASIS)


def compose(outer, inner):
    return tuple(apply(outer, b) for b in inner)


def preserves_d(cols):
    return all(cols[j][k] == 0 for j in DIAG for k in RAD)


def fmt(a):
    return "(" + ",".join(map(str, a)) + ")"


def fmt_map(cols):
    return "; ".join(f"{NAMES[j]}->{fmt(cols[j])}" for j in range(D))


def main():
    basis_cdims = [CDIM[b] for b in BASIS]
    candidates = {k: [a for a in ELTS if CDIM[a] == k] for k in set(basis_cdims)}
    print("basis centralizer dimensions", dict(zip(NAMES, basis_cdims)))
    print("candidate counts", {k: len(v) for k, v in candidates.items()})

    # phi(delta)=delta, hence phi(ea)=delta+phi(eb)+phi(ec).
    # Enumerate only eb,eab,eac,ec; ea is then determined.
    strong = []
    rank_ok = 0
    cdim_ok = 0
    c4 = candidates[4]
    for eb, eab, eac, ec in product(c4, repeat=4):
        ea = add(DELTA, add(eb, ec))
        if CDIM[ea] != 3:
            continue
        cdim_ok += 1
        # columns in basis order ea,eab,eac,eb,ec
        cols = (ea, eab, eac, eb, ec)
        if rank(cols) != D:
            continue
        rank_ok += 1
        if is_strong(cols):
            strong.append(cols)
    print("candidate tuples passing cdim", cdim_ok, "rank", rank_ok, "strong", len(strong))

    shifts = []
    source_count = 0
    for flat in product(range(P), repeat=15):
        alpha = tuple(tuple(flat[row * D + j] for j in range(D)) for row in range(3))
        if not source_equations(alpha):
            continue
        source_count += 1
        s = shift_columns(alpha)
        if rank(s) == D and is_strong(s):
            shifts.append((alpha, s))
    print("shifts passing source equations", source_count, "bijective strong", len(shifts))

    units = [a for a in ELTS if all(a[j] for j in DIAG)]
    inners = [(u, inner_columns(u)) for u in units]
    print("units", len(units), "distinct inner maps", len({x[1] for x in inners}))

    failures = []
    witnesses = []
    trials = 0
    for phi in strong:
        found = None
        for alpha, s in shifts:
            sphi = compose(s, phi)
            for u, inner in inners:
                trials += 1
                candidate = compose(inner, sphi)
                if preserves_d(candidate):
                    found = (alpha, u, candidate)
                    break
            if found:
                break
        if found is None:
            failures.append(phi)
        elif len(witnesses) < 10:
            witnesses.append((phi, found))

    out = {
        "poset": "a<b, a<c (V)",
        "field": "F_2",
        "basis": NAMES,
        "dimension": D,
        "basis_centralizer_dimensions": dict(zip(NAMES, basis_cdims)),
        "centralizer_dimension_distribution": dict(sorted(Counter(CDIM.values()).items())),
        "candidate_counts": {str(k): len(v) for k, v in candidates.items()},
        "candidate_tuples_passing_cdim": cdim_ok,
        "candidate_tuples_passing_rank": rank_ok,
        "bijective_strong_maps": len(strong),
        "source_shift_matrices": source_count,
        "bijective_strong_shifts": len(shifts),
        "units": len(units),
        "normalized": len(strong) - len(failures),
        "counterexamples": len(failures),
        "shift_unit_trials_until_first_witness": trials,
        "failure_maps": [fmt_map(x) for x in failures],
        "strong_maps": [fmt_map(x) for x in strong],
        "sample_witnesses": [
            {"phi": fmt_map(phi),
             "alpha": alpha,
             "unit": u,
             "normalized": fmt_map(candidate)}
            for phi, (alpha, u, candidate) in witnesses
        ],
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
