"""Exact finite-dimensional algebra toolkit over F_p for BD-41.

Elements are encoded as integers 0 <= x < p^d in little-endian base p
(coordinate i has place value p^i).  Addition is coordinatewise mod p
(NOT integer addition).
"""
from __future__ import annotations
import itertools
import numpy as np


class Algebra:
    def __init__(self, p: int, mult, names=None, label=""):
        self.p = int(p)
        self.mult = np.array(mult, dtype=np.int64) % self.p  # mult[i,j,k]: e_i e_j = sum_k mult[i,j,k] e_k
        self.d = self.mult.shape[0]
        assert self.mult.shape == (self.d, self.d, self.d)
        self.n = self.p ** self.d
        self.label = label
        self.names = names if names is not None else [f"e{i}" for i in range(self.d)]
        self._X = None
        self._pow = None

    # ---------- element encoding ----------
    def digits_all(self):
        if self._X is None:
            N = self.n
            X = np.empty((N, self.d), dtype=np.int64)
            r = np.arange(N, dtype=np.int64)
            for i in range(self.d):
                X[:, i] = (r // (self.p ** i)) % self.p
            self._X = X
        return self._X

    def encode(self, coords):
        c = np.asarray(coords, dtype=np.int64) % self.p
        if c.ndim == 1:
            return int((c * (self.p ** np.arange(self.d))).sum() % self.n)
        if c.size == 0:
            return np.zeros((0,), dtype=np.int64)
        return (c * (self.p ** np.arange(self.d))).sum(axis=-1).astype(np.int64)

    def decode(self, x):
        return [(int(x) // (self.p ** i)) % self.p for i in range(self.d)]

    def basis(self, i):
        return self.encode([1 if j == i else 0 for j in range(self.d)])

    # ---------- multiplication ----------
    def mul_vec(self, a, b):
        a = np.asarray(a, dtype=np.int64) % self.p
        b = np.asarray(b, dtype=np.int64) % self.p
        out = np.zeros(self.d, dtype=np.int64)
        nz_a = np.nonzero(a)[0]
        nz_b = np.nonzero(b)[0]
        for i in nz_a:
            ai = int(a[i])
            for j in nz_b:
                coeff = ai * int(b[j]) % self.p
                out = (out + coeff * self.mult[i, j]) % self.p
        return out

    def mul_all_square(self):
        """Return (N,d) array x*x for all x in A."""
        X = self.digits_all()
        N = self.n
        out = np.zeros((N, self.d), dtype=np.int64)
        for i in range(self.d):
            for j in range(self.d):
                c = self.mult[i, j]
                if not c.any():
                    continue
                coeff = (X[:, i] * X[:, j]) % self.p
                for k in np.nonzero(c)[0]:
                    out[:, k] = (out[:, k] + coeff * int(c[k])) % self.p
        return out

    def square_zero_mask(self):
        sq = self.mul_all_square()
        return ~sq.any(axis=1)

    def square_zero_elements(self):
        return np.nonzero(self.square_zero_mask())[0]

    # ---------- linear algebra over F_p ----------
    def rref_basis(self, rows):
        """Return list of pivot rows (as int arrays length d) spanning rows."""
        rows = np.array(rows, dtype=np.int64) % self.p
        if rows.size == 0:
            return np.zeros((0, self.d), dtype=np.int64)
        A = rows.copy()
        m = A.shape[0]
        piv = 0
        for col in range(self.d):
            if piv >= m:
                break
            nz = np.nonzero(A[piv:, col])[0]
            if len(nz) == 0:
                continue
            r = piv + int(nz[0])
            if r != piv:
                A[[piv, r]] = A[[r, piv]]
            inv = pow(int(A[piv, col]), -1, self.p)
            A[piv] = (A[piv] * inv) % self.p
            for r2 in range(m):
                if r2 != piv and A[r2, col] != 0:
                    A[r2] = (A[r2] - int(A[r2, col]) * A[piv]) % self.p
            piv += 1
        return A[:piv]

    def in_span(self, vec, basis):
        if basis.shape[0] == 0:
            return not np.any(vec % self.p)
        aug = np.vstack([basis, np.asarray(vec, dtype=np.int64) % self.p])
        r1 = self.rref_basis(basis)
        r2 = self.rref_basis(aug)
        return r1.shape[0] == r2.shape[0]

    def subspace_in_span(self, sub_basis, span_basis):
        for r in sub_basis:
            if not self.in_span(r, span_basis):
                return False
        return True

    # ---------- derived sets ----------
    def commutator_span(self):
        rows = []
        for i in range(self.d):
            for j in range(self.d):
                v = (self.mult[i, j] - self.mult[j, i]) % self.p
                if v.any():
                    rows.append(v)
        return self.rref_basis(rows)

    def span_of_square_zero(self):
        S = self.square_zero_elements()
        X = self.digits_all()[S]
        # reduce in batches to bound memory
        basis = np.zeros((0, self.d), dtype=np.int64)
        for start in range(0, X.shape[0], 2000):
            batch = X[start:start+2000]
            basis = self.rref_basis(np.vstack([basis, batch]))
            if basis.shape[0] == self.d:
                break
        return basis

    def ad_matrices_all(self):
        """Return list of unique flattened matrices of ad_y: x -> xy - yx,
        for all y in A, plus count of y represented."""
        # L_i: left multiplication by e_i, R_i: right multiplication by e_i
        d, p = self.d, self.p
        X = self.digits_all()
        # For each y, matrix M with columns M[:,i] = L_i y - R_i y.
        # Lmat[i][k,j] = mult[i,j,k]; Rmat[i][k,j] = mult[j,i,k]
        # We compute for all y: M_all[y, k, i] = sum_j (mult[i,j,k]-mult[j,i,k]) y_j
        Mabs = np.zeros((self.n, d, d), dtype=np.int8)
        for i in range(d):
            D = (self.mult[i] - self.mult[:, i, :].T) % p  # careful shapes
            # Wait: R_i[k,j] = mult[j,i,k] => matrix R_i = mult[:,i,:].T?  mult[j,i,k] transposed (k,j) -> mult[:,i,:].T indeed
            # D[k,j] = mult[i,j,k] - mult[j,i,k]
            D = (self.mult[i, :, :].T - self.mult[:, i, :].T) % p
            if D.any():
                # M_all[:, :, i] = Y @ D.T  (since col_i = D @ y) -> entry [y,k] = sum_j y_j D[k,j]
                Mabs[:, :, i] = (X @ D.T) % p
        flat = Mabs.reshape(self.n, d * d)
        uniq = np.unique(flat, axis=0)
        return Mabs, uniq

    def commutator_elements(self):
        """Return boolean mask length N of elements that are single commutators."""
        d, p = self.d, self.p
        X = self.digits_all()
        Mabs, uniq = self.ad_matrices_all()
        mask = np.zeros(self.n, dtype=bool)
        mask[0] = True
        # Enumerate image of each unique ad_y over F_p.
        pw = p ** np.arange(d)
        for flat in uniq:
            if not flat.any():
                continue
            M = flat.reshape(d, d)
            # RREF rows of M (image = row space? columns are images of basis x; flatten [k,i] column i. We want column space)
            # Convert columns to rows: M.T rows
            B = self.rref_basis(M.T)  # basis of image
            r = B.shape[0]
            if r == 0:
                continue
            # enumerate all p^r linear combinations
            coeffs = np.array(list(itertools.product(range(p), repeat=r)), dtype=np.int64)
            vecs = (coeffs @ B) % p
            idx = (vecs * pw).sum(axis=1).astype(np.int64)
            mask[idx] = True
        return mask

    # ---------- additive BFS ----------
    def bfs_distances(self, S=None, max_layers=None):
        """Distance from 0 to each element as min number of elements of S summing to it.
        Returns dist array length N, -1 unreachable, plus layer counts list."""
        N, p, d = self.n, self.p, self.d
        if S is None:
            S = self.square_zero_elements()
        S = np.asarray(S, dtype=np.int64)
        S = S[S != 0]
        X = self.digits_all()
        Xs = X[S]
        dist = np.full(N, -1, dtype=np.int32)
        dist[0] = 0
        frontier = np.array([0], dtype=np.int64)
        counts = [1]
        k = 0
        while frontier.size > 0:
            k += 1
            if max_layers is not None and k > max_layers:
                break
            # generate all y = x + s coordinatewise
            new_list = []
            # chunk frontier to control memory
            chunk = max(1, int(2_000_000 // max(1, S.size)))
            for st in range(0, frontier.size, chunk):
                fr = frontier[st:st+chunk]
                if fr.size == 0:
                    continue
                A = X[fr]  # (nf, d)
                # shape (nf, ns, d) could be large; do in subchunks if needed
                arr = (A[:, None, :] + Xs[None, :, :]) % p
                idx = (arr * (p ** np.arange(d))).sum(axis=2).astype(np.int64)
                new_list.append(idx.ravel())
            if new_list:
                idx = np.concatenate(new_list)
            else:
                idx = np.zeros(0, dtype=np.int64)
            if idx.size:
                idx = np.unique(idx)
                idx = idx[dist[idx] == -1]
            if idx.size == 0:
                counts.append(0)
                break
            dist[idx] = k
            frontier = idx
            counts.append(int(idx.size))
            if dist.max() == k and (dist >= 0).sum() == N:
                break
        return dist, counts


# ---------------- constructors ----------------

def matrix_algebra(p, n, triangular=False, label=None):
    pairs = []
    for i in range(n):
        for j in range(n):
            if (not triangular) or i <= j:
                pairs.append((i, j))
    idx = {ij: k for k, ij in enumerate(pairs)}
    d = len(pairs)
    mult = np.zeros((d, d, d), dtype=np.int64)
    for a, (i, j) in enumerate(pairs):
        for b, (k, l) in enumerate(pairs):
            if j == k and (i, l) in idx:
                mult[a, b, idx[(i, l)]] = 1
    names = [f"E{i+1}{j+1}" for i, j in pairs]
    if label is None:
        label = ("T" if triangular else "M") + str(n) + f"(F{p})"
    return Algebra(p, mult, names=names, label=label)


def path_algebra(p, vertices, arrows, label):
    """vertices: list of names; arrows: list (source_index, target_index, name).
    Basis: vertices first, then paths in increasing length (BFS composition)."""
    # Build list of paths represented as tuples of arrow indices; include length-0 at vertices
    # We'll iteratively generate all paths.
    paths = [("v", i) for i in range(vertices)]
    arrow_paths = [(a,) for a in range(len(arrows))]
    all_paths = paths + arrow_paths
    changed = True
    # generate longer paths by concatenation
    def path_vertices(path):
        if path[0] == "v":
            return (path[1], path[1])
        a0 = path[0]
        src = arrows[a0][0]
        tgt = arrows[path[-1]][1]
        return (src, tgt)
    base_paths = list(all_paths)
    while True:
        new = []
        for pth in all_paths:
            if pth[0] == "v":
                continue
            sv, tv = path_vertices(pth)
            for a in range(len(arrows)):
                if arrows[a][0] == tv:
                    npth = pth + (a,)
                    if npth not in all_paths and npth not in new:
                        new.append(npth)
        if not new:
            break
        all_paths.extend(new)
    idx = {pth: k for k, pth in enumerate(all_paths)}
    d = len(all_paths)
    mult = np.zeros((d, d, d), dtype=np.int64)
    for a, pth in enumerate(all_paths):
        for b, qth in enumerate(all_paths):
            # concatenate pth then qth if endpoint pth == startpoint qth
            pv = path_vertices(pth)
            qv = path_vertices(qth)
            if pth[0] == "v" and qth[0] == "v":
                if pth[1] == qth[1]:
                    mult[a, b, idx[pth]] = 1
            elif pth[0] == "v":
                if pth[1] == qv[0]:
                    mult[a, b, idx[qth]] = 1
            elif qth[0] == "v":
                if pv[1] == qth[1]:
                    mult[a, b, idx[pth]] = 1
            else:
                if pv[1] == qv[0]:
                    comb = pth + qth
                    if comb in idx:
                        mult[a, b, idx[comb]] = 1
    names = []
    for pth in all_paths:
        if pth[0] == "v":
            names.append(f"e{pth[1]+1}")
        else:
            names.append("".join(arrows[a][2] for a in pth))
    return Algebra(p, mult, names=names, label=label)


def trivial_extension(A, label=None):
    """B = A[eps]/(eps^2), central eps; basis (e_i,0) then (0,e_i)."""
    d = A.d
    p = A.p
    D = 2 * d
    mult = np.zeros((D, D, D), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            c = A.mult[i, j]
            for k in range(d):
                v = int(c[k])
                if v:
                    mult[i, j, k] = (mult[i, j, k] + v) % p          # (e_i,0)(e_j,0)
                    mult[i, d + j, d + k] = (mult[i, d + j, d + k] + v) % p  # (e_i,0)(0,e_j)
                    mult[d + i, j, d + k] = (mult[d + i, j, d + k] + v) % p  # (0,e_i)(e_j,0)
    names = [f"({nm},0)" for nm in A.names] + [f"(0,{nm})" for nm in A.names]
    if label is None:
        label = f"T({A.label},{A.label})"
    return Algebra(p, mult, names=names, label=label)


# ---------------- posets and incidence algebras ----------------

def labelled_posets(n):
    """All strict partial orders on {0,...,n-1} as frozensets of ordered pairs."""
    pairs = [(i, j) for i in range(n) for j in range(n) if i < j]
    out = []
    for choice in itertools.product([0, 1, 2], repeat=len(pairs)):
        rel = set()
        for (i, j), c in zip(pairs, choice):
            if c == 1:
                rel.add((i, j))
            elif c == 2:
                rel.add((j, i))
        # transitive?
        ok = True
        for (a, b) in rel:
            for (c, d) in rel:
                if b == c and (a, d) not in rel:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(frozenset(rel))
    return out


def canon_poset(n, rel):
    best = None
    for perm in itertools.permutations(range(n)):
        # new labels: i -> perm[i]
        img = frozenset((perm[a], perm[b]) for (a, b) in rel)
        key = tuple(sorted(img))
        if best is None or key < best:
            best = key
    return best


def unlabelled_posets(n):
    seen = {}
    for rel in labelled_posets(n):
        c = canon_poset(n, rel)
        if c not in seen:
            seen[c] = rel
    return [seen[k] for k in sorted(seen)]


def incidence_algebra(p, n, rel, label):
    """rel is strict partial order (set of (i,j), i<j).  Basis pairs (i,j) with i==j or (i,j) in rel."""
    pairs = []
    for i in range(n):
        for j in range(n):
            if i == j or (i, j) in rel:
                pairs.append((i, j))
    idx = {ij: k for k, ij in enumerate(pairs)}
    d = len(pairs)
    mult = np.zeros((d, d, d), dtype=np.int64)
    for a, (x, y) in enumerate(pairs):
        for b, (u, v) in enumerate(pairs):
            if y == u and (x, v) in idx:
                mult[a, b, idx[(x, v)]] = 1
    names = [f"e{x+1}{y+1}" for x, y in pairs]
    return Algebra(p, mult, names=names, label=label), pairs


def poset_description(n, rel):
    return f"n={n}, rel={sorted(rel)}"


if __name__ == "__main__":
    for p in (2, 3):
        for n in (2, 3):
            for tri in (False, True):
                A = matrix_algebra(p, n, triangular=tri)
                S = A.square_zero_elements()
                Cs = A.commutator_span()
                Sspan = A.span_of_square_zero()
                print(A.label, "d=", A.d, "N=", A.n, "|S|=", len(S),
                      "dim[A,A]=", Cs.shape[0], "dim spanS=", Sspan.shape[0],
                      "comm_in_span=", A.subspace_in_span(Cs, Sspan))
