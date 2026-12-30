"""Consolidated exact computation for BD-41 (requested algebras).

Every quantity is computed by exact arithmetic over F_p (integers / numpy
int64 reduced modulo p).  No floating point, no randomness.
"""
from __future__ import annotations
import json, os, sys, time
from itertools import product
import numpy as np
from finite_algebra import (Algebra, matrix_algebra, path_algebra,
                            incidence_algebra, trivial_extension,
                            unlabelled_posets)
from bd41_core import Space, rref_rows, radical_basis_indices, analyze_space


def basis_string(A, vec, coords=None):
    """Human-readable linear combination of A.names from ambient coefficient vector."""
    v = np.asarray(vec, dtype=np.int64) % A.p
    if coords is not None:
        v = (np.asarray(coords, dtype=np.int64) % A.p) @ np.eye(A.d, dtype=np.int64)[:len(coords)] if False else v
    terms = []
    for i, a in enumerate(v):
        a = int(a) % A.p
        if a:
            nm = A.names[i]
            if a == 1:
                terms.append(nm)
            else:
                terms.append(f"{a}*{nm}")
    return " + ".join(terms) if terms else "0"


def solve_linear_system(cols, c, p):
    """Solve sum_j y_j cols[j] = c over F_p. cols: list of d-vectors, c d-vector.
    Returns y vector or None."""
    cols = [np.asarray(v, dtype=np.int64) % p for v in cols]
    c = np.asarray(c, dtype=np.int64) % p
    d = len(c)
    if d == 0:
        return np.zeros(0, dtype=np.int64)
    M = np.zeros((d, d), dtype=np.int64)
    for j, v in enumerate(cols):
        M[:, j] = v
    aug = np.hstack([M, c.reshape(-1, 1)])
    row = 0
    pivots = []
    for col in range(d):
        nz = np.nonzero(aug[row:, col])[0]
        if len(nz) == 0:
            continue
        k = row + int(nz[0])
        if k != row:
            aug[[row, k]] = aug[[k, row]]
        inv = pow(int(aug[row, col]), -1, p)
        aug[row] = (aug[row] * inv) % p
        for r in range(d):
            if r != row and aug[r, col] != 0:
                aug[r] = (aug[r] - int(aug[r, col]) * aug[row]) % p
        pivots.append(col)
        row += 1
        if row == d:
            break
    # consistency
    for r in range(row, d):
        if np.any(aug[r, :d]) == 0 and aug[r, d] % p != 0:
            return None
    y = np.zeros(d, dtype=np.int64)
    for r, col in enumerate(pivots):
        y[col] = aug[r, d] % p
    return y


def ad_columns(A, x):
    """Columns of y -> x*y - y*x: col_j = x*e_j - e_j*x."""
    p, d = A.p, A.d
    x = np.asarray(x, dtype=np.int64) % p
    cols = []
    eye = np.eye(d, dtype=np.int64)
    for j in range(d):
        ej = eye[j]
        cols.append((A.mul_vec(x, ej) - A.mul_vec(ej, x)) % p)
    return cols


def find_preimage(A, c_amb, max_candidates=None):
    """Find x,y in A with x*y - y*x = c_amb.  Search x by increasing support."""
    p, d = A.p, A.d
    c = np.asarray(c_amb, dtype=np.int64) % p
    if not np.any(c):
        return np.zeros(d, dtype=np.int64), np.zeros(d, dtype=np.int64)
    X = A.digits_all()
    weights = (X != 0).sum(axis=1)
    order = np.argsort(weights, kind="stable")
    limit = A.n if max_candidates is None else min(A.n, max_candidates)
    for cnt, idx in enumerate(order[:limit]):
        x = X[int(idx)]
        cols = ad_columns(A, x)
        y = solve_linear_system(cols, c, p)
        if y is not None:
            # verify exactly
            if np.all((A.mul_vec(x, y) - A.mul_vec(y, x)) % p == c):
                return x.copy(), y
    return None


def reconstruct_decomposition(V, S_idx_nonzero, dist, target_idx):
    """Return list of subspace coordinate arrays of square-zero elements summing to target."""
    p = V.p
    X = V.digits_all()
    cur = int(target_idx)
    parts = []
    while dist[cur] > 0:
        cur_vec = X[cur]
        found = False
        for s in S_idx_nonzero:
            prev = (cur_vec - X[int(s)]) % p
            idx = V.encode(prev)
            if dist[idx] == dist[cur] - 1:
                parts.append(X[int(s)].copy())
                cur = int(idx)
                found = True
                break
        if not found:
            raise RuntimeError("decomposition reconstruction failed")
    return parts


def algebra_details(A, Vbasis, family, label=None, y_space=None, special_comm=None):
    """Run the full exact analysis and attach witness certificates."""
    t0 = time.time()
    label = label or A.label
    V = Space(A, Vbasis, label=label)
    Smask = V.square_zero_elements_ambient_check()
    Sspan = V.span_of_mask(Smask)
    if special_comm is not None:
        # special_comm: (Cspan_ambient_rows, all_commutators_subspace_true, x_fixed_ambient)
        Craw, C_amb_basis, x_fixed = special_comm
        # map Craw (ambient basis in V) to V coords
        Ccoords = V.to_coords(C_amb_basis)
        spanC = rref_rows(Ccoords, V.r, A.p)
        # enumerate all elements of spanC in V coords -> mask
        coeffs = np.array(list(product(range(A.p), repeat=spanC.shape[0])), dtype=np.int64) if spanC.shape[0] else np.zeros((1, 0), dtype=np.int64)
        vecs = (coeffs @ spanC) % A.p if spanC.shape[0] else np.zeros((1, V.r), dtype=np.int64)
        Cids = V.encode(vecs)
        Cmask = np.zeros(V.n, dtype=bool)
        Cmask[Cids] = True
        # verify via fixed x: ad_x on B is surjective onto spanC
        cols = ad_columns(A, x_fixed)
        rank = rref_rows(np.array(cols, dtype=np.int64), A.d, A.p).shape[0]
        assert rank == spanC.shape[0], (rank, spanC.shape[0])
        Cspan = spanC
    else:
        Cmask, Cspan = V.commutator_mask_and_span(y_space=y_space)
    incl = V.subset_in_span(Cspan, Sspan)
    res = {
        "label": label,
        "family": family,
        "algebra_names": list(A.names),
        "p": A.p,
        "dim": A.d,
        "subspace_dim": V.r,
        "nS": int(Smask.sum()),
        "dim_A_commutator_span": int(Cspan.shape[0]),
        "dim_spanS": int(Sspan.shape[0]),
        "nC": int(Cmask.sum()),
        "comm_in_spanS": bool(incl),
    }
    if not incl:
        res["N"] = "infinity"
        res["time_s"] = round(time.time() - t0, 3)
        return res, V, Smask, Cmask, None
    dist, counts = V.bfs_distances(Smask)
    cd = dist[Cmask]
    assert np.all(cd >= 0), "commutator not reached"
    maxk = int(cd.max()) if res["nC"] else 0
    res["layers"] = counts
    res["N"] = maxk
    if maxk > 0:
        wid = int(np.nonzero(Cmask & (dist == maxk))[0][0])
    else:
        wid = 0
    wcoord = V.decode(wid)
    wamb = V.ambient(np.array([wcoord]))[0]
    res["witness_coords"] = wcoord
    res["witness_ambient"] = wamb.tolist()
    res["witness_named"] = basis_string(A, wamb)
    if special_comm is not None and np.array_equal(wamb, np.array([0]*A.d)) is False:
        # use explicit known preimage passed via special_comm tuple? handled outside
        pass
    if maxk == 0:
        res["x_ambient"] = [0] * A.d
        res["y_ambient"] = [0] * A.d
        res["summands_ambient"] = []
        res["x_named"] = res["y_named"] = "0"
    else:
        pre = None
        if special_comm is not None and len(special_comm) > 3 and special_comm[3] is not None:
            pre = special_comm[3]
        if pre is None:
            pre = find_preimage(A, wamb)
        assert pre is not None, f"no commutator preimage found for witness of {label}"
        x, y = pre
        x = np.asarray(x, dtype=np.int64) % A.p
        y = np.asarray(y, dtype=np.int64) % A.p
        assert np.all((A.mul_vec(x, y) - A.mul_vec(y, x)) % A.p == wamb % A.p)
        res["x_ambient"] = x.tolist()
        res["y_ambient"] = y.tolist()
        res["x_named"] = basis_string(A, x)
        res["y_named"] = basis_string(A, y)
        S_idx_nonzero = np.nonzero(Smask)[0]
        S_idx_nonzero = S_idx_nonzero[S_idx_nonzero != 0]
        parts = reconstruct_decomposition(V, S_idx_nonzero, dist, wid)
        parts_amb = [V.ambient(p.reshape(1, -1))[0] for p in parts]
        # verify each square-zero and sum
        total = np.zeros(A.d, dtype=np.int64)
        for s in parts_amb:
            assert np.all(A.mul_vec(s, s) % A.p == 0), "summand not square-zero"
            total = (total + s) % A.p
        assert np.array_equal(total % A.p, wamb % A.p), "summands do not sum to witness"
        assert len(parts_amb) == maxk
        res["summands_ambient"] = [s.tolist() for s in parts_amb]
        res["summands_named"] = [basis_string(A, s) for s in parts_amb]
    res["time_s"] = round(time.time() - t0, 3)
    return res, V, Smask, Cmask, dist


def radical_basis(A):
    idx = radical_basis_indices(A)
    return np.eye(A.d, dtype=np.int64)[idx]


def main():
    results = []
    t_start = time.time()

    # ---------- matrix and triangular algebras ----------
    for p in (2, 3):
        for n in (2, 3):
            for triangular in (False, True):
                A = matrix_algebra(p, n, triangular=triangular)
                if triangular:
                    B = radical_basis(A)
                    fam = "upper triangular T_n"
                else:
                    B = np.eye(A.d, dtype=np.int64)
                    fam = "full matrix M_n"
                res, *_ = algebra_details(A, B, fam)
                results.append(res)

    # ---------- incidence algebras on 3 and 4 points ----------
    for p in (2, 3):
        for n in (3, 4):
            for k, rel in enumerate(unlabelled_posets(n)):
                A, pairs = incidence_algebra(p, n, rel,
                                             label=f"I(P{n}_{k},F{p})")
                res, *_ = algebra_details(A, radical_basis(A), "incidence algebra")
                res["poset_n"] = n
                res["poset_index"] = k
                res["poset_rel"] = sorted([list(x) for x in rel])
                res["n_relations"] = len(rel)
                results.append(res)

    # ---------- path algebras ----------
    for p in (2, 3):
        A2 = path_algebra(p, 2, [(0, 1, 'a')], f"kA2(F{p})")
        A3 = path_algebra(p, 3, [(0, 1, 'a'), (1, 2, 'b')], f"kA3(F{p})")
        K = path_algebra(p, 2, [(0, 1, 'a'), (0, 1, 'b')], f"kKron(F{p})")
        for A in (A2, A3, K):
            res, *_ = algebra_details(A, radical_basis(A), "path algebra")
            results.append(res)

    # ---------- trivial extensions ----------
    for p in (2, 3):
        k = Algebra(p, [[[1]]], names=["1"], label=f"k(F{p})")
        D = trivial_extension(k, label=f"T(k,k)(F{p})")
        res, *_ = algebra_details(D, radical_basis(D), "trivial extension")
        results.append(res)
        A2 = path_algebra(p, 2, [(0, 1, 'a')], f"kA2(F{p})")
        A3 = path_algebra(p, 3, [(0, 1, 'a'), (1, 2, 'b')], f"kA3(F{p})")
        K = path_algebra(p, 2, [(0, 1, 'a'), (0, 1, 'b')], f"kKron(F{p})")
        for A in (A2, A3, K):
            B = trivial_extension(A)
            if not (p == 3 and A.label.startswith("kA3")):
                res, *_ = algebra_details(B, radical_basis(B), "trivial extension")
                results.append(res)
            else:
                # Special exact handling of B = T3[eps]/(eps^2) over F3:
                # [B,B] = J_A + eps*J_A has dimension 6; ad_x for
                # x = diag(1,0,2) (embedded in A) is onto this 6-dim space.
                # Verify surjectivity and enumerate all 3^6 commutators.
                t0 = time.time()
                Vbasis = radical_basis(B)
                V = Space(B, Vbasis, label=B.label)
                Smask = V.square_zero_elements_ambient_check()
                Sspan = V.span_of_mask(Smask)
                Crows = B.commutator_span()
                # x = diag(1,0,2) in T3 coordinates in A (names e1,e2,e3,a,b,ab)
                xA = np.array([1, 0, 2, 0, 0, 0], dtype=np.int64)
                xB = np.concatenate([xA, np.zeros(B.d - A.d, dtype=np.int64)])
                cols = ad_columns(B, xB)
                rank = rref_rows(np.array(cols, dtype=np.int64), B.d, B.p).shape[0]
                Ccoords = V.to_coords(Crows)
                spanC = rref_rows(Ccoords, V.r, B.p)
                assert rank == spanC.shape[0] == 6
                # enumerate all elements of Cspan
                coeffs = np.array(list(product(range(B.p), repeat=spanC.shape[0])), dtype=np.int64)
                vecs = (coeffs @ spanC) % B.p
                Cmask = np.zeros(V.n, dtype=bool)
                Cmask[V.encode(vecs)] = True
                incl = V.subset_in_span(spanC, Sspan)
                dist, counts = V.bfs_distances(Smask)
                cd = dist[Cmask]
                maxk = int(cd.max())
                wid = int(np.nonzero(Cmask & (dist == maxk))[0][0])
                wcoord = V.decode(wid)
                wamb = V.ambient(np.array([wcoord]))[0]
                # explicit witness c = E12+E23 in constant part, preimage x=diag(1,0,2), y=E12+E23
                idx_name = {nm: i for i, nm in enumerate(B.names)}
                # constant part names are (e_i,0) and (a,0),(b,0),(ab,0)
                yB = np.zeros(B.d, dtype=np.int64)
                # T3 names: e1,e2,e3,a=E12,b=E23,ab=E13
                yB[idx_name["(a,0)"]] = 1
                yB[idx_name["(b,0)"]] = 1
                c_expected = (B.mul_vec(xB, yB) - B.mul_vec(yB, xB)) % B.p
                assert np.array_equal(c_expected % B.p, wamb % B.p), (c_expected, wamb)
                S_idx_nonzero = np.nonzero(Smask)[0]
                S_idx_nonzero = S_idx_nonzero[S_idx_nonzero != 0]
                parts = reconstruct_decomposition(V, S_idx_nonzero, dist, wid)
                parts_amb = [V.ambient(p.reshape(1, -1))[0] for p in parts]
                total = np.zeros(B.d, dtype=np.int64)
                for s in parts_amb:
                    assert np.all(B.mul_vec(s, s) % B.p == 0)
                    total = (total + s) % B.p
                assert np.array_equal(total % B.p, wamb % B.p)
                res = {
                    "label": B.label,
                    "family": "trivial extension",
                    "algebra_names": list(B.names),
                    "p": B.p,
                    "dim": B.d,
                    "subspace_dim": V.r,
                    "nS": int(Smask.sum()),
                    "dim_A_commutator_span": 6,
                    "dim_spanS": int(Sspan.shape[0]),
                    "nC": int(Cmask.sum()),
                    "comm_in_spanS": bool(incl),
                    "layers": counts,
                    "N": maxk,
                    "witness_coords": wcoord,
                    "witness_ambient": wamb.tolist(),
                    "witness_named": basis_string(B, wamb),
                    "x_ambient": xB.tolist(),
                    "y_ambient": yB.tolist(),
                    "x_named": basis_string(B, xB),
                    "y_named": basis_string(B, yB),
                    "summands_ambient": [s.tolist() for s in parts_amb],
                    "summands_named": [basis_string(B, s) for s in parts_amb],
                    "time_s": round(time.time() - t0, 3),
                }
                results.append(res)

    # ---------- write JSON and human-readable table ----------
    here = os.path.dirname(os.path.abspath(__file__))
    outdir = os.path.join(here, "..", "..", "results")
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "bd41-exact-table.json"), "w") as f:
        json.dump(results, f, indent=1)

    lines = []
    lines.append("BD-41 exact enumeration table")
    lines.append("Columns: label | dim | subspace_dim | |S| | dim[A,A] | dim spanS | [A,A] in spanS | |C| | N(A)")
    lines.append("-" * 120)
    for r in results:
        lines.append(f"{r['label']:16s} | d={r['dim']:2d} | sub={r['subspace_dim']:2d} | |S|={r['nS']:5d} | "
                     f"dimC={r['dim_A_commutator_span']:2d} | dimS={r['dim_spanS']:2d} | in={str(r['comm_in_spanS']):5s} | "
                     f"|C|={r['nC']:6d} | N={r['N']}")
    lines.append("")
    lines.append("Witness certificates (one maximum-length commutator per algebra):")
    for r in results:
        if r.get("N", 0) == 0:
            continue
        lines.append(f"[{r['label']}] N={r['N']}: c = {r['witness_named']}")
        lines.append(f"   x = {r['x_named']} ; y = {r['y_named']} ; x*y-y*x = c")
        if r["N"] >= 2:
            lines.append(f"   {r['N']} square-zero summands: " + " || ".join(r.get("summands_named", [])))
    with open(os.path.join(outdir, "bd41-exact-output.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nTOTAL {len(results)} algebras; time {time.time()-t_start:.2f}s")


if __name__ == "__main__":
    main()
