#!/usr/bin/env python3
"""Exact F_p census for the five 5-point height-two posets P1--P5
(incidence dimension 10 and one non-cover relation).

All arithmetic is exact modulo p (p=2 or 3). For each poset we enumerate:
  * every 4-dimensional totally isotropic subspace M of Q = A/Z(A);
  * the abelian 5-subspaces E = Z(A) + M, self-centralizing ones, and those
    with the exact centralizer-dimension multiset of D;
  * H1/H2 normalizability conditions and the exact count of bijective strong
    shifts from the solution space of source equations (5)-(7) by
    inclusion-exclusion over (8)-(9);
  * units, distinct inner conjugates of D, and (for each candidate) whether
    it satisfies the exact normalization criterion H1 & H2.
"""
import argparse
import itertools
import json
import os
import sys
import time
from collections import Counter, defaultdict

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
from spectrum_incidence import Incidence, rref, nullspace

CASES = {
    "P1": [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2)],
    "P2": [(0, 1), (0, 2), (0, 3), (1, 2), (4, 2)],
    "P3": [(0, 1), (0, 2), (0, 3), (1, 2), (4, 3)],
    "P4": [(0, 1), (0, 2), (1, 2), (3, 2), (3, 4)],
    "P5": [(0, 1), (0, 2), (1, 2), (3, 2), (4, 2)],
}


def rank_mod(rows, p, ncols):
    return len(rref(rows, p, ncols))


def enumerate_subspaces(p, n, k):
    """All k-subspaces of F_p^n in canonical RREF."""
    from itertools import combinations
    out = []
    for pivots in combinations(range(n), k):
        pivset = set(pivots)
        free_positions = [(i, c) for i in range(k) for c in range(n)
                          if c not in pivset and c > pivots[i]]
        for vals in itertools.product(range(p), repeat=len(free_positions)):
            rows = [[0] * n for _ in range(k)]
            for i, c in enumerate(pivots):
                rows[i][c] = 1
            for (i, c), v in zip(free_positions, vals):
                rows[i][c] = v
            out.append(rows)
    return out


def graph_bridges(A):
    edges = [tuple(r) for r in A.strict]
    adj0 = defaultdict(set)
    for a, b in edges:
        adj0[a].add(b); adj0[b].add(a)
    bridges = []
    for e in edges:
        adj = {v: set() for v in range(A.n)}
        for a, b in edges:
            if (a, b) == e or (b, a) == e:
                continue
            adj[a].add(b); adj[b].add(a)
        x, y = e
        seen = {x}; stack = [x]
        while stack:
            z = stack.pop()
            for w in adj[z]:
                if w not in seen:
                    seen.add(w); stack.append(w)
        if y not in seen:
            bridges.append(e)
    return set(bridges)


def affine_count(rows, rhs, p, d):
    """Number of x in F_p^d satisfying rows x = rhs, or 0 if inconsistent."""
    a = [[int(v) % p for v in row] + [int(b) % p] for row, b in zip(rows, rhs)]
    m = len(a)
    if m == 0:
        return p ** d
    r = 0
    for c in range(d):
        piv = next((i for i in range(r, m) if a[i][c]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(v * inv) % p for v in a[r]]
        for i in range(r + 1, m):
            if a[i][c]:
                f = a[i][c]
                a[i] = [(a[i][j] - f * a[r][j]) % p for j in range(d + 1)]
        r += 1
    for i in range(r, m):
        if all(a[i][j] == 0 for j in range(d)) and a[i][d] != 0:
            return 0
    return p ** (d - r)


def count_strong_shifts(A, shift_basis):
    """Exact count of alpha in the solution space of (5)-(7) satisfying (8),(9)."""
    p, n, N = A.p, A.n, A.N
    d = len(shift_basis)
    # alpha_r(z) is linear in coordinate vector c length d
    # Build alpha basis functions: for each alpha-basis t, alpha_r at vertex z
    ab = []
    for t in range(d):
        coord = [0] * d
        coord[t] = 1
        alpha = A.alpha_from_coordinates(coord, shift_basis)
        ab.append(alpha)

    def linear_form(func):
        return [func(ab[t]) % p for t in range(d)]

    covers = [(x, y) for (x, y) in A.strict if A.is_cover((x, y))]
    events = []  # each event is (rows, rhs) affine system
    for x, y in covers:
        # A_c = t_c(alpha(e_x)) = alpha[e_x][diag x] - alpha[e_x][diag y]
        def val(alpha, x=x, y=y):
            a = alpha[A.diag[x]]
            return (a[A.diag[x]] - a[A.diag[y]]) % p
        events.append(([linear_form(val)], [p - 1]))  # A_c = -1
    # event (9): alpha(delta) = -delta, value at each vertex z equals -1
    rows = []
    for z in range(n):
        def valz(alpha, z=z):
            s = 0
            for r in A.diag:
                s += alpha[r][A.diag[z]]
            return s % p
        rows.append(linear_form(valz))
    events.append((rows, [p - 1] * n))

    total = 0
    for mask in range(1 << len(events)):
        rows = []
        rhs = []
        bits = 0
        for i, (er, eb) in enumerate(events):
            if mask >> i & 1:
                rows.extend(er); rhs.extend(eb); bits += 1
        cnt = affine_count(rows, rhs, p, d)
        total += (-1) ** bits * cnt
    return total


def fast_inverse(A, v):
    """Inverse of a unit in an incidence algebra with triangular convention."""
    p, n, N = A.p, A.n, A.N
    # Solve v * w = delta by topological recursion on (x,y)
    # v_xy = 0 unless x<=y; diag v_xx nonzero.
    w = [0] * N
    order = sorted(A.strict, key=lambda xy: (xy[0] - xy[1], xy[0], xy[1]))
    # intervals: recursive by length using interval_length
    pairs = [(i, i) for i in range(n)] + list(A.strict)
    pairs.sort(key=lambda xy: A.interval_length(xy[0], xy[1]))
    for x, y in pairs:
        idx = A.idx[(x, y)]
        if x == y:
            w[idx] = pow(v[A.diag[x]], -1, p)
        else:
            s = 0
            # sum over z with x <= z <= y, z != x: v_{xz} w_{zy} = 0
            for z in range(n):
                if z != x and (x, z) in A.idx and (z, y) in A.idx:
                    s += v[A.idx[(x, z)]] * w[A.idx[(z, y)]]
            w[idx] = (-s * pow(v[A.diag[x]], -1, p)) % p
    return tuple(w)


def fast_mul(A, a, b):
    p = A.p
    out = [0] * A.N
    for i, (x, y) in enumerate(A.rel):
        if a[i] == 0:
            continue
        for j, (u, v) in enumerate(A.rel):
            if y == u and b[j]:
                k = A.idx[(x, v)]
                out[k] = (out[k] + a[i] * b[j]) % p
    return tuple(out)


def construct_witness(A, E, covers, noncovers, bridges, p):
    """Construct alpha, v0, v1 from the height-two normalization theorem
    and verify Ad_{v1 v0} S_alpha(E) = D exactly."""
    N, n = A.N, A.n
    delta = A.diagonal([1] * n)
    alpha = [tuple([0] * N) for _ in range(N)]

    def tv(a, c):
        return (a[A.diag[c[0]]] - a[A.diag[c[1]]]) % p

    def uv(a, c):
        return a[A.idx[c]] % p

    def apply_alpha(a):
        out = list(a)
        for r, coef in enumerate(a):
            if coef:
                ar = alpha[r]
                for k in range(N):
                    out[k] = (out[k] + coef * ar[k]) % p
        return tuple(out)

    mu = {}
    for c in covers:
        pairs = [(tv(a, c), uv(a, c)) for a in E]
        nz = next((pr for pr in pairs if pr != (0, 0)), None)
        if nz is None:
            mu[c] = 0
            continue
        t0, u0 = nz
        # verify all pairs proportional (abelianness at cover)
        for t, u in pairs:
            assert (t * u0 - u * t0) % p == 0
        if t0 != 0:
            mu[c] = (u0 * pow(t0, -1, p)) % p
        else:
            # radical line; H1 implies bridge
            assert c in bridges, ("radical line at non-bridge cover", c)
            mu[c] = 1
            # cut idempotent: 1 on component of A.strict minus c containing source x
            x, y = c
            adj = {v: set() for v in range(n)}
            for e in A.strict:
                if e == c:
                    continue
                adj[e[0]].add(e[1]); adj[e[1]].add(e[0])
            seen = {x}; stack = [x]
            while stack:
                z = stack.pop()
                for w in adj[z]:
                    if w not in seen:
                        seen.add(w); stack.append(w)
            vals = [1 if v in seen else 0 for v in range(n)]
            dcut = A.diagonal(vals)
            assert tv(dcut, c) == 1 % p
            alpha[A.idx[c]] = dcut

    E1 = [apply_alpha(a) for a in E]
    assert len(rref(E1, p, N)) == n

    v0 = list(delta)
    for c in covers:
        m = mu[c]
        if m:
            v0[A.idx[c]] = (v0[A.idx[c]] + m) % p
    v0 = tuple(v0)
    v0inv = fast_inverse(A, v0)
    E2 = [fast_mul(A, fast_mul(A, v0, a), v0inv) for a in E1]

    # exactly one non-cover pair in P1--P5
    assert len(noncovers) == 1
    c = noncovers[0]
    tvs = [tv(a, c) for a in E2]
    idx0 = next((i for i, t in enumerate(tvs) if t != 0), None)
    assert idx0 is not None, "H2 failed"
    a0 = E2[idx0]
    nu = (uv(a0, c) * pow(tv(a0, c), -1, p)) % p
    for a in E2:
        assert (uv(a, c) - nu * tv(a, c)) % p == 0
    v1 = list(delta)
    v1[A.idx[c]] = (v1[A.idx[c]] + nu) % p
    v1 = tuple(v1)
    v1inv = fast_inverse(A, v1)
    E3 = [fast_mul(A, fast_mul(A, v1, a), v1inv) for a in E2]
    assert rref(E3, p, N) == rref(list(A.D), p, N)
    return True


def run_case(name, rel, p, do_units=True):
    t0 = time.time()
    A = Incidence(p, 5, rel)
    N, n = A.N, A.n
    drop = A.diag[-1]
    keep = [k for k in range(N) if k != drop]
    d = len(keep)  # 9

    def lift(q):
        v = [0] * N
        for c, k in zip(q, keep):
            v[k] = c
        return tuple(v)

    rad_idx = list(A.rad)
    nrad = len(rad_idx)  # 5

    # precompute rank rho for all Q elements
    basis_keep = [A.basis[k] for k in keep]
    # bilinear commutator outputs in strict-coordinate space
    # ad_mats[i] = 5 x 9 matrix of comm(e_i, e_j) restricted to rad coords
    ad_mats = []
    for ii, k in enumerate(keep):
        rows = [[0] * d for _ in range(nrad)]
        for jj, k2 in enumerate(keep):
            c = A.comm(A.basis[k], A.basis[k2])
            for rr, ridx in enumerate(rad_idx):
                rows[rr][jj] = c[ridx] % p
        ad_mats.append(rows)

    rho_cache = {}
    def rho_of_q(q):
        if q in rho_cache:
            return rho_cache[q]
        M = [[0] * d for _ in range(nrad)]
        for ii, ci in enumerate(q):
            if ci:
                am = ad_mats[ii]
                for rr in range(nrad):
                    row = M[rr]
                    amr = am[rr]
                    for jj in range(d):
                        row[jj] = (row[jj] + ci * amr[jj]) % p
        r = rank_mod(M, p, d)
        rho_cache[q] = r
        return r

    # target spectrum on T = D/Z (diagonal reps with dropped diag = 0)
    keep_diag = [k for k in A.diag if k != drop]
    target_counter = Counter()
    for vals in itertools.product(range(p), repeat=n - 1):
        q = [0] * d
        for c, k in zip(vals, keep_diag):
            q[keep.index(k)] = c
        target_counter[rho_of_q(tuple(q))] += 1

    covers = [(x, y) for (x, y) in A.strict if A.is_cover((x, y))]
    noncovers = [(x, y) for (x, y) in A.strict if not A.is_cover((x, y))]
    bridges = graph_bridges(A)
    nonbridge_covers = [c for c in covers if c not in bridges]

    # projection row vectors for covers and noncovers
    def proj_rows(pair):
        x, y = pair
        trow = [0] * d
        if A.diag[x] != drop:
            trow[keep.index(A.diag[x])] = (trow[keep.index(A.diag[x])] + 1) % p
        if A.diag[y] != drop:
            trow[keep.index(A.diag[y])] = (trow[keep.index(A.diag[y])] - 1) % p
        urow = [0] * d
        if (x, y) in A.idx:
            urow[keep.index(A.idx[(x, y)])] = 1
        return trow, urow

    cover_proj = {c: proj_rows(c) for c in covers}
    noncover_proj = {c: proj_rows(c) for c in noncovers}

    # choices at each cover: zero (None) or canonical projective line (v0,v1)
    line_reps = [(1, m) for m in range(p)] + [(0, 1)]
    choices_per_cover = [None] + line_reps
    constraint_options = {}
    for c in covers:
        trow, urow = cover_proj[c]
        opts = []
        for ch in choices_per_cover:
            if ch is None:
                opts.append([trow, urow])
            else:
                v0, v1 = ch
                # v0*u - v1*t = 0
                row = [(v0 * urow[j] - v1 * trow[j]) % p for j in range(d)]
                opts.append([row])
        constraint_options[c] = opts

    # enumerate all 4-subspaces M of Q compatible with cover projections
    candidate_spaces = set()
    for choice_idx in itertools.product(range(len(choices_per_cover)), repeat=len(covers)):
        rows = []
        for c, ci in zip(covers, choice_idx):
            rows.extend(constraint_options[c][ci])
        Wbasis = nullspace(rows, p, d)
        wdim = len(Wbasis)
        if wdim < 4:
            continue
        if wdim == 4:
            M = rref(Wbasis, p, d)
            candidate_spaces.add(M)
        else:
            # map all 4-subspaces of F_p^wdim to Q
            for sub in enumerate_subspaces(p, wdim, 4):
                vecs = []
                for coeff in sub:
                    v = [0] * d
                    for ci, wb in zip(coeff, Wbasis):
                        if ci:
                            for j in range(d):
                                v[j] = (v[j] + ci * wb[j]) % p
                    vecs.append(v)
                candidate_spaces.add(rref(vecs, p, d))
    candidate_spaces = sorted(candidate_spaces)

    # filter abelian, self-centralizing, spectrum
    abelian = 0
    selfcent = 0
    candidates = []
    h1_bad_candidates = 0
    h2_bad_candidates = 0
    blocked_candidates = []
    normalized_constructively = 0
    delta = A.diagonal([1] * n)
    for M in candidate_spaces:
        lifts = [lift(q) for q in M]
        ok = True
        for i in range(4):
            for j in range(i + 1, 4):
                if any(A.comm(lifts[i], lifts[j])):
                    ok = False; break
            if not ok:
                break
        if not ok:
            continue
        abelian += 1
        E = rref([delta] + lifts, p, N)
        assert len(E) == 5
        if N - rank_mod(A.centralizer_rows(E), p, N) != 5:
            continue
        selfcent += 1
        cnt = Counter()
        for coeff in itertools.product(range(p), repeat=4):
            q = [0] * d
            for ci, vb in zip(coeff, M):
                if ci:
                    for j in range(d):
                        q[j] = (q[j] + ci * vb[j]) % p
            cnt[rho_of_q(tuple(q))] += 1
        if cnt != target_counter:
            continue
        candidates.append(M)
        # H1 and H2 checks on M (same as E because t,u vanish on Z)
        h1bad = False
        for c in nonbridge_covers:
            trow, urow = cover_proj[c]
            tvals = [sum(row[j] * q[j] for j in range(d)) % p for row in M for q in [row]]
            # careful: evaluate functional on basis rows of M
            tvals = [sum(trow[j] * q[j] for j in range(d)) % p for q in M]
            uvals = [sum(urow[j] * q[j] for j in range(d)) % p for q in M]
            if all(v == 0 for v in tvals) and any(v != 0 for v in uvals):
                h1bad = True
        h2bad = False
        for c in noncovers:
            trow, urow = noncover_proj[c]
            tvals = [sum(trow[j] * q[j] for j in range(d)) % p for q in M]
            if all(v == 0 for v in tvals):
                h2bad = True
        if h1bad:
            h1_bad_candidates += 1
        if h2bad:
            h2_bad_candidates += 1
        if h1bad or h2bad:
            blocked_candidates.append(M)
        else:
            construct_witness(A, E, covers, noncovers, bridges, p)
            normalized_constructively += 1

    # shift space and exact count of bijective strong shifts
    shift_basis, nv = A.shift_space()
    strong_shifts = count_strong_shifts(A, shift_basis)

    # units count and distinct inner conjugates of D
    units_count = ((p - 1) ** n) * (p ** len(A.strict))
    conj_count = None
    if do_units:
        conj_set = set()
        for vals in itertools.product(range(p), repeat=N):
            if any(vals[k] == 0 for k in A.diag):
                continue
            v = tuple(vals)
            vinv = fast_inverse(A, v)
            imgs = [fast_mul(A, fast_mul(A, v, b), vinv) for b in A.basis]
            E = rref([A.apply_linear_images(imgs, dd) for dd in A.D], p, N)
            conj_set.add(E)
        conj_count = len(conj_set)

    rec = {
        "poset": name, "field": p, "dim": N,
        "strict_relations": [list(c) for c in A.strict],
        "covers": [list(c) for c in covers],
        "noncovers": [list(c) for c in noncovers],
        "bridges": [list(c) for c in sorted(bridges)],
        "nonbridge_covers": [list(c) for c in nonbridge_covers],
        "ambient_4spaces_checked": len(candidate_spaces),
        "abelian_4_spaces": abelian,
        "self_centralizing": selfcent,
        "D_spectrum": {str(k): v for k, v in sorted(target_counter.items())},
        "candidates": len(candidates),
        "H1_bad_candidates": h1_bad_candidates,
        "H2_bad_candidates": h2_bad_candidates,
        "blocked_candidates": len(blocked_candidates),
        "constructively_normalized": normalized_constructively,
        "shift_solution_dim": len(shift_basis),
        "shift_variables": nv,
        "bijective_strong_shifts": strong_shifts,
        "units": units_count,
        "distinct_inner_conjugates_D": conj_count,
        "elapsed_seconds": round(time.time() - t0, 3),
    }
    print(f"{name} p={p}: ambient={len(candidate_spaces)} abelian={abelian} selfcent={selfcent} "
          f"candidates={len(candidates)} H1bad={h1_bad_candidates} H2bad={h2_bad_candidates} "
          f"blocked={len(blocked_candidates)} norm_ok={normalized_constructively} shifts_dim={len(shift_basis)} strong_shifts={strong_shifts} "
          f"units={units_count} conj={conj_count} sec={rec['elapsed_seconds']}", flush=True)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=2, choices=[2, 3])
    ap.add_argument("--cases", default="P1,P2,P3,P4,P5")
    ap.add_argument("--output", default=None)
    ap.add_argument("--no-units", action="store_true")
    args = ap.parse_args()
    out = {}
    for name in args.cases.split(","):
        out[name] = run_case(name, CASES[name], args.p, do_units=not args.no_units)
    if args.output:
        with open(args.output, "w") as f:
            json.dump(out, f, indent=2)
            f.write("\n")

if __name__ == "__main__":
    main()
