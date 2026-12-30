"""Subspace-restricted exact enumeration for BD-41.

For triangular/incidence/path/trivial-extension algebras all square-zero
elements and all commutators lie in the Jacobson radical J (or in [A,A] for
full matrix algebras), so BFS can be done in a subspace of small dimension.
Every reduction is either mathematically proved (see results report) or
checked against full enumeration on the small members.
"""
from __future__ import annotations
import itertools
import time
import numpy as np
from finite_algebra import Algebra, matrix_algebra, path_algebra, incidence_algebra, trivial_extension
from finite_algebra import labelled_posets, canon_poset, unlabelled_posets, poset_description


def rref_rows(rows, d, p):
    rows = np.asarray(rows, dtype=np.int64) % p
    if rows.size == 0:
        return np.zeros((0, d), dtype=np.int64)
    A = rows.copy()
    m = A.shape[0]
    piv = 0
    for col in range(d):
        if piv >= m:
            break
        nz = np.nonzero(A[piv:, col])[0]
        if len(nz) == 0:
            continue
        r = piv + int(nz[0])
        if r != piv:
            A[[piv, r]] = A[[r, piv]]
        inv = pow(int(A[piv, col]), -1, p)
        A[piv] = (A[piv] * inv) % p
        for r2 in range(m):
            if r2 != piv and A[r2, col] != 0:
                A[r2] = (A[r2] - int(A[r2, col]) * A[piv]) % p
        piv += 1
    return A[:piv]


class Space:
    """Subspace V = rowspan(B) of A, with coordinates in basis B encoded base p."""
    def __init__(self, A: Algebra, B, label=""):
        self.A = A
        self.p = A.p
        B = np.asarray(B, dtype=np.int64) % A.p
        self.B = rref_rows(B, A.d, A.p) if B.size else np.zeros((0, A.d), dtype=np.int64)
        self.r = self.B.shape[0]
        self.n = self.p ** self.r
        self.label = label or A.label
        self._X = None

    def digits_all(self):
        if self._X is None:
            N, r, p = self.n, self.r, self.p
            X = np.empty((N, r), dtype=np.int64)
            idx = np.arange(N, dtype=np.int64)
            for i in range(r):
                X[:, i] = (idx // (p ** i)) % p
            self._X = X
        return self._X

    def ambient(self, coords):
        c = np.atleast_2d(np.asarray(coords, dtype=np.int64) % self.p)
        return (c @ self.B) % self.p

    def encode(self, coords):
        c = np.asarray(coords, dtype=np.int64) % self.p
        r, p = self.r, self.p
        pw = p ** np.arange(r) if r else np.zeros(0, dtype=np.int64)
        if c.ndim == 1:
            return int((c * pw).sum() % self.n)
        if c.ndim == 2 and c.shape[1] == 0:
            return np.zeros(c.shape[0], dtype=np.int64)
        if c.size == 0:
            return np.zeros(0, dtype=np.int64)
        return (c * pw).sum(axis=-1).astype(np.int64)

    def decode(self, x):
        return [(int(x) // (self.p ** i)) % self.p for i in range(self.r)]

    def to_coords(self, amb_vecs):
        """Express ambient vectors (known to lie in V) in basis B."""
        amb = np.atleast_2d(np.asarray(amb_vecs, dtype=np.int64) % self.p)
        B = self.B
        # choose r ambient pivot columns P such that B[:,P] is invertible:
        # find r independent rows of B.T (d x r)
        M0 = B.T.copy()  # d ambient rows, r cols
        rows = list(range(B.shape[1]))
        pivcols = []  # ambient indices chosen
        W = M0.copy()
        rr = 0
        for col in range(self.r):
            nz = np.nonzero(W[rr:, col])[0]
            assert len(nz) > 0
            k = rr + int(nz[0])
            if k != rr:
                W[[rr, k]] = W[[k, rr]]
                rows[rr], rows[k] = rows[k], rows[rr]
            pivcols.append(rows[rr])
            inv = pow(int(W[rr, col]), -1, self.p)
            W[rr] = (W[rr] * inv) % self.p
            for r2 in range(rr + 1, W.shape[0]):
                if W[r2, col] != 0:
                    W[r2] = (W[r2] - int(W[r2, col]) * W[rr]) % self.p
            rr += 1
        P = np.array(pivcols, dtype=np.int64)
        M = B[:, P]  # r x r, invertible (columns P)
        aug = np.hstack([M.copy(), np.eye(self.r, dtype=np.int64)])
        for col in range(self.r):
            nz = np.nonzero(aug[col:, col])[0]
            assert len(nz) > 0
            k = col + int(nz[0])
            if k != col:
                aug[[col, k]] = aug[[k, col]]
            inv = pow(int(aug[col, col]), -1, self.p)
            aug[col] = (aug[col] * inv) % self.p
            for r2 in range(self.r):
                if r2 != col and aug[r2, col] != 0:
                    aug[r2] = (aug[r2] - int(aug[r2, col]) * aug[col]) % self.p
        Minv = aug[:, self.r:]
        coords = (amb[:, P] @ Minv) % self.p
        return coords

    def contains_ambient(self, amb_vecs):
        amb = np.atleast_2d(np.asarray(amb_vecs, dtype=np.int64) % self.p)
        coords = self.to_coords(amb)  # will raise/assert if not in rowspace? no, invert only pivot subset
        # verify reconstruction
        rec = (coords @ self.B) % self.p
        return np.all(rec % self.p == amb % self.p, axis=1)

    # ----- enumeration in subspace -----
    def square_zero_elements_ambient_check(self, subspace_mask=True):
        """Return mask over all p^r subspace elements whose ambient square is 0.
        If the subspace is not closed under multiplication, this still computes
        ambient product x*x and tests zero."""
        A = self.A
        X = self.digits_all()
        V = self.ambient(X)  # (N,d)
        sq = np.zeros_like(V)
        for i in range(A.d):
            for j in range(A.d):
                c = A.mult[i, j]
                if not c.any():
                    continue
                coeff = (V[:, i] * V[:, j]) % self.p
                for k in np.nonzero(c)[0]:
                    sq[:, k] = (sq[:, k] + coeff * int(c[k])) % self.p
        return ~sq.any(axis=1)

    def span_of_mask(self, mask):
        X = self.digits_all()[mask]
        basis = np.zeros((0, self.r), dtype=np.int64)
        for st in range(0, X.shape[0], 2000):
            basis = rref_rows(np.vstack([basis, X[st:st+2000]]), self.r, self.p)
            if basis.shape[0] == self.r:
                break
        return basis

    def subset_in_span(self, sub_rows, span_rows):
        r_span = rref_rows(span_rows, self.r, self.p).shape[0]
        v = np.vstack([span_rows, sub_rows]) if (len(span_rows) or len(sub_rows)) else np.zeros((0, self.r), dtype=np.int64)
        r_both = rref_rows(v, self.r, self.p).shape[0]
        return r_span == r_both

    def all_ambient_elements(self):
        X = self.digits_all()
        return self.ambient(X), X

    def bfs_distances(self, S_mask):
        """BFS in additive group of V using S_mask (boolean over V elements)."""
        N, p, r = self.n, self.p, self.r
        X = self.digits_all()
        S_idx = np.nonzero(S_mask)[0]
        S_idx = S_idx[S_idx != 0]
        Xs = X[S_idx]
        dist = np.full(N, -1, dtype=np.int32)
        dist[0] = 0
        frontier = np.array([0], dtype=np.int64)
        counts = [1]
        pw = p ** np.arange(r) if r else np.zeros(0, dtype=np.int64)
        k = 0
        while frontier.size > 0:
            k += 1
            new_list = []
            chunk = max(1, int(3_000_000 // max(1, S_idx.size * max(1, r))))
            for st in range(0, frontier.size, chunk):
                fr = frontier[st:st+chunk]
                Aarr = X[fr]
                arr = (Aarr[:, None, :] + Xs[None, :, :]) % p
                idx = (arr * pw).sum(axis=2).astype(np.int64)
                new_list.append(idx.ravel())
            idx = np.concatenate(new_list) if new_list else np.zeros(0, dtype=np.int64)
            if idx.size:
                idx = np.unique(idx)
                idx = idx[dist[idx] == -1]
            if idx.size == 0:
                counts.append(0)
                break
            dist[idx] = k
            frontier = idx
            counts.append(int(idx.size))
            if k > 100:
                break
        return dist, counts

    def commutator_mask_and_span(self, y_space=None):
        """Compute commutator set in ambient A via ad_y for y in y_space (default all A),
        express in V coordinates, return (mask over V, span rows in V coords).
        Uses A.ad_matrices_all when y_space is all A, else builds matrices for given y."""
        A = self.A
        p, d = self.p, A.d
        # build matrices of ad_y for all y in y_space ambient vectors (n_y, d)
        if y_space is None:
            _, uniq = A.ad_matrices_all()
            # uniq are flattened M[k,i] = column i entry k? Wait in A.ad_matrices_all
            # Mabs[y,k,i]; flattened reshape (n,d*d) has row-major: index k*d+i.
            # We only need unique images; redo directly from unique flat arrays.
            flats = uniq
        else:
            Y = np.atleast_2d(np.asarray(y_space, dtype=np.int64) % p)
            flats_list = []
            for y in Y:
                flat = np.zeros(d * d, dtype=np.int8)
                for i in range(d):
                    # column i = e_i*y - y*e_i
                    col = A.mul_vec(np.eye(d, dtype=np.int64)[i], y) - A.mul_vec(y, np.eye(d, dtype=np.int64)[i])
                    col = col % p
                    # flat index k*d + i
                    flat[np.arange(d) * d + i] = col.astype(np.int8)
                flats_list.append(flat)
            flats = np.unique(np.array(flats_list, dtype=np.int8), axis=0)
        amb_set = np.zeros(A.n, dtype=bool)
        amb_set[0] = True
        pw = p ** np.arange(d)
        for flat in flats:
            if not flat.any():
                continue
            M = flat.reshape(d, d)  # M[k,i]
            # image = column space of M; rref rows of M.T
            Bimg = rref_rows(M.T % p, d, p)
            im_r = Bimg.shape[0]
            if im_r == 0:
                continue
            coeffs = np.array(list(itertools.product(range(p), repeat=im_r)), dtype=np.int64)
            vecs = (coeffs @ Bimg) % p
            idx = (vecs * pw).sum(axis=1).astype(np.int64)
            amb_set[idx] = True
        # convert ambient vectors in amb_set to V coords; verify all lie in V
        amb_idx = np.nonzero(amb_set)[0]
        amb_vecs = A.digits_all()[amb_idx]
        coords = self.to_coords(amb_vecs)
        rec = (coords @ self.B) % p
        if not np.all(rec == amb_vecs):
            raise RuntimeError("commutator outside subspace V")
        mask = np.zeros(self.n, dtype=bool)
        mask[self.encode(coords)] = True
        # span of commutators in V coords
        span = rref_rows(coords, self.r, p)
        return mask, span


def analyze_space(A, Vbasis, y_space=None, label=None, full_s_check=None):
    t0 = time.time()
    V = Space(A, Vbasis, label=label or A.label)
    Smask = V.square_zero_elements_ambient_check()
    Sspan = V.span_of_mask(Smask)
    Cmask, Cspan = V.commutator_mask_and_span(y_space=y_space)
    incl = V.subset_in_span(Cspan, Sspan)
    res = {
        "label": A.label,
        "d": A.d,
        "subspace_dim": V.r,
        "subspace_size": V.n,
        "nS": int(Smask.sum()),
        "dim_C": int(Cspan.shape[0]),
        "dim_spanS": int(Sspan.shape[0]),
        "comm_in_spanS": bool(incl),
        "nC": int(Cmask.sum()),
    }
    if full_s_check is not None:
        res["full_S_count"] = full_s_check
        res["S_equals_J_count"] = (full_s_check == int(Smask.sum()))
    if incl:
        dist, counts = V.bfs_distances(Smask)
        cd = dist[Cmask]
        maxk = int(cd.max()) if res["nC"] else 0
        res["layers"] = counts
        res["maxk"] = maxk
        if maxk > 0:
            w_idx = int(np.nonzero(Cmask & (dist == maxk))[0][0])
        else:
            w_idx = 0
        res["witness_coords"] = V.decode(w_idx)
        res["witness_ambient"] = V.ambient(np.array([V.decode(w_idx)]))[0].tolist()
        res["witness_reachable"] = bool(dist[w_idx] == maxk)
    res["time_s"] = round(time.time() - t0, 3)
    return res, V, Smask, Cmask, dist if incl else None


def radical_basis_indices(A):
    """For the basic algebras used here (incidence, triangular, acyclic path,
    trivial extension of such), the radical is the span of basis elements that
    are not primitive diagonal idempotents.  A basis element e_i is a diagonal
    idempotent iff e_i^2 = e_i exactly (mult[i,i] has a single 1 at i)."""
    idx = []
    for i in range(A.d):
        is_idem = (A.mult[i, i, i] % A.p == 1) and all(
            A.mult[i, i, k] % A.p == 0 for k in range(A.d) if k != i)
        if not is_idem:
            idx.append(i)
    return idx


if __name__ == "__main__":
    # quick test T4(F3), T3 etc
    for p in (2, 3):
        for n in (2, 3, 4):
            A = matrix_algebra(p, n, triangular=True)
            idx = radical_basis_indices(A)
            B = np.eye(A.d, dtype=np.int64)[idx]
            res, V, Smask, Cmask, dist = analyze_space(A, B)
            print(res, flush=True)
