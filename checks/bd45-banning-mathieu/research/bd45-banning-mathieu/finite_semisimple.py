#!/usr/bin/env python3
"""
Exact finite-field test for BD-45.

For a finite-dimensional semisimple algebra A over a finite field F_p
(a direct product of matrix algebras M_{n_i}(F_{q_i})), we test whether
every commuting trace q(x)=B(x,x) of a biadditive map B:A x A -> A is of
standard form

    q(x) = lambda x^2 + mu(x) x + nu(x,x)

with lambda in C (extended centroid = product of the centers F_{q_i}),
mu: A -> C additive, and nu: A x A -> C biadditive.

All arithmetic is exact over F_p.  No floating point, no randomization.
The commuting condition [q(x),x]=0 is imposed as a polynomial identity on
F_p^D using the reduction x_i^p = x_i (functions on F_p).
"""
import sys
from itertools import combinations_with_replacement
import numpy as np

def inv_mod(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError
    return pow(int(a), p-2, p)

def rref_mod(A, p):
    """Return (R, pivots) with R in reduced row echelon form over F_p.
    A may be a 2D numpy int array or list of lists; rows are modified copies."""
    A = np.array(A, dtype=np.int64) % p
    if A.ndim == 1:
        A = A.reshape(1, -1)
    n, m = A.shape
    r = 0
    pivots = []
    for c in range(m):
        if r >= n:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            tmp = A[r].copy(); A[r] = A[i]; A[i] = tmp
        inv = inv_mod(A[r, c], p)
        if inv != 1:
            A[r] = (A[r] * inv) % p
        col = A[:, c].copy()
        col[r] = 0
        idx = np.nonzero(col)[0]
        if len(idx) > 0:
            A[idx] = (A[idx] - np.outer(col[idx], A[r])) % p
        pivots.append(c)
        r += 1
    return A[:r], pivots

def nullspace_mod(R, pivots, m, p):
    """Basis of nullspace of the rref matrix R (rows=constraints, cols=m)."""
    pivot_set = set(pivots)
    free = [j for j in range(m) if j not in pivot_set]
    basis = []
    for f in free:
        v = np.zeros(m, dtype=np.int64)
        v[f] = 1
        for i, c in enumerate(pivots):
            # R[i,c]=1 and R[i, f] coefficient
            v[c] = (-R[i, f]) % p
        basis.append(v % p)
    return basis

def rank_mod(A, p):
    if len(A) == 0:
        return 0
    R, _ = rref_mod(A, p)
    return R.shape[0]

# ---------- finite field F_{p^f} ----------
def poly_mul_mod(a, b, modpoly, p):
    # a,b,modpoly lists low->high; modpoly monic degree f
    f = len(modpoly) - 1
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i+j] = (res[i+j] + ai*bj) % p
    # reduce
    for k in range(len(res)-1, f-1, -1):
        c = res[k] % p
        if c:
            # x^k = x^{k-f} * x^f, and x^f = -sum_{i<f} modpoly[i] x^i
            for i in range(f):
                res[k-f+i] = (res[k-f+i] - c * modpoly[i]) % p
            res[k] = 0
    return res[:f]

def poly_eval(a, x, p):
    val = 0
    for c in reversed(a):
        val = (val * x + c) % p
    return val

def find_irreducible(p, f):
    if f == 1:
        return [0, 1]  # x
    # brute force monic polynomials of degree f; sufficient for small f (<=3)
    import itertools
    for coeffs in itertools.product(range(p), repeat=f):
        poly = list(coeffs) + [1]
        # test no roots (valid irreducibility test for f <= 3)
        if f <= 3:
            if all(poly_eval(poly, x, p) != 0 for x in range(p)):
                return poly
        else:
            raise NotImplementedError("f>3 not implemented")
    raise RuntimeError("no irreducible polynomial found")

class FiniteField:
    def __init__(self, p, f):
        self.p = p; self.f = f
        self.modpoly = find_irreducible(p, f)
        # multiplication table of basis elements (as vectors length f)
        self.mul = [[None]*f for _ in range(f)]
        for i in range(f):
            ei = [0]*f; ei[i] = 1
            for j in range(f):
                ej = [0]*f; ej[j] = 1
                self.mul[i][j] = poly_mul_mod(ei, ej, self.modpoly, p)

class SemisimpleAlg:
    """Product of M_{n_k}(F_{p^{f_k}}), viewed as an F_p-algebra."""
    def __init__(self, p, components):
        # components: list of (n, f)
        self.p = p
        self.components = components
        self.fields = [FiniteField(p, f) for (n, f) in components]
        # basis indexed by (k, a, b, t)
        self.basis_index = {}
        self.basis = []
        for k, (n, f) in enumerate(components):
            for a in range(n):
                for b in range(n):
                    for t in range(f):
                        self.basis_index[(k, a, b, t)] = len(self.basis)
                        self.basis.append((k, a, b, t))
        self.D = len(self.basis)
        self.dimC = sum(f for (n, f) in components)
        self.build_multiplication()
        self.build_center_basis()

    def build_multiplication(self):
        D = self.D; p = self.p
        mult = np.zeros((D, D, D), dtype=np.int64)
        for i, (k1, a, b, t) in enumerate(self.basis):
            n1, f1 = self.components[k1]
            for j, (k2, c, d, u) in enumerate(self.basis):
                if k1 != k2 or b != c:
                    continue
                prod_field = self.fields[k1].mul[t][u]  # length f1
                for l, coeff in enumerate(prod_field):
                    out = self.basis_index[(k1, a, d, l)]
                    mult[i, j, out] = (mult[i, j, out] + coeff) % p
        self.mult = mult

    def build_center_basis(self):
        p = self.p; D = self.D
        C = []
        for k, (n, f) in enumerate(self.components):
            for t in range(f):
                v = np.zeros(D, dtype=np.int64)
                for a in range(n):
                    v[self.basis_index[(k, a, a, t)]] = 1
                C.append(v)
        self.center_basis = np.array(C, dtype=np.int64) % p

    def multiply_vectors(self, u, v):
        # sum_{i,j} u_i v_j mult[i,j,:]
        left = np.tensordot(u % self.p, self.mult, axes=([0], [0]))  # left[j,out] = sum_i u_i mult[i,j,out]
        res = np.tensordot(v % self.p, left, axes=([0], [0]))        # sum_j v_j left[j,out]
        return res % self.p

    def center_element(self, coeffs):
        # coeffs length dimC
        return (np.array(coeffs, dtype=np.int64) @ self.center_basis) % self.p

    def pair_list(self):
        return [(a, b) for a in range(self.D) for b in range(a, self.D)]

    def var_index(self, pairs, pair_pos, gamma):
        return pair_pos * self.D + gamma

    def reduce_exponent(self, e):
        # function reduction on F_p: x^e = x^{1+(e-1 mod p-1)} for e>=1
        p = self.p
        if e == 0:
            return 0
        return 1 + ((e - 1) % (p - 1))

    def constraint_matrix(self):
        """Rows of linear equations on quadratic-form coefficients
        q_{alpha,beta} in A (alpha<=beta), imposing [q(x),x]=0 for all x."""
        p = self.p; D = self.D
        pairs = self.pair_list()
        pair_pos = {pr: i for i, pr in enumerate(pairs)}
        M = len(pairs) * D
        rows = {}  # key (monomial tuple, delta) -> dict var->coef
        T = self.mult  # T[gamma, bp, delta]
        for pi, (a, b) in enumerate(pairs):
            for bp in range(D):
                # reduced monomial exponent of x_a x_b x_bp
                ex = [0]*D
                ex[a] += 1; ex[b] += 1; ex[bp] += 1
                ex = tuple(self.reduce_exponent(e) for e in ex)
                # bracket of basis gamma with basis bp
                for gamma in range(D):
                    br = (T[gamma, bp, :] - T[bp, gamma, :]) % p
                    nz = np.nonzero(br)[0]
                    if len(nz) == 0:
                        continue
                    vi = pi * D + int(gamma)
                    for delta in nz:
                        key = (ex, int(delta))
                        d = rows.get(key)
                        if d is None:
                            d = {}; rows[key] = d
                        coef = int(br[delta]) % p
                        d[vi] = (d.get(vi, 0) + coef) % p
        mat = np.zeros((len(rows), M), dtype=np.int64)
        for r, (key, d) in enumerate(rows.items()):
            for vi, coef in d.items():
                mat[r, vi] = coef % p
        # drop zero rows
        nzrows = np.nonzero(np.any(mat != 0, axis=1))[0]
        return mat[nzrows], M, pairs

    def standard_form_basis(self, pairs):
        """Row vectors (length M) spanning all standard-form quadratic maps."""
        p = self.p; D = self.D; M = len(pairs) * D
        pair_pos = {pr: i for i, pr in enumerate(pairs)}
        basis = []
        # 1) lambda x^2, lambda in center basis
        for c in self.center_basis:
            v = np.zeros(M, dtype=np.int64)
            for pi, (a, b) in enumerate(pairs):
                if a == b:
                    prod = self.multiply_vectors(c, self.mult[a, a])
                else:
                    prod = self.multiply_vectors(c, (self.mult[a, b] + self.mult[b, a]) % p)
                for gamma in range(D):
                    v[pi * D + gamma] = prod[gamma] % p
            basis.append(v)
        # 2) mu_jk(x) x : mu(a) = (coefficient of basis vector j in a) * c
        for j in range(D):
            unit_j = np.zeros(D, dtype=np.int64); unit_j[j] = 1
            for c in self.center_basis:
                v = np.zeros(M, dtype=np.int64)
                for pi, (a, b) in enumerate(pairs):
                    if a == b:
                        if j == a:
                            prod = self.multiply_vectors(c, unit_j)  # c * e_a
                            for gamma in range(D):
                                v[pi * D + gamma] = (v[pi * D + gamma] + prod[gamma]) % p
                    else:
                        if j == a:
                            prod = self.multiply_vectors(c, unit_vector(D, b))  # c * e_b
                            for gamma in range(D):
                                v[pi * D + gamma] = (v[pi * D + gamma] + prod[gamma]) % p
                        if j == b:
                            prod = self.multiply_vectors(c, unit_vector(D, a))
                            for gamma in range(D):
                                v[pi * D + gamma] = (v[pi * D + gamma] + prod[gamma]) % p
                basis.append(v)
        # 3) nu in C quadratic forms
        for c in self.center_basis:
            for pi, (a, b) in enumerate(pairs):
                v = np.zeros(M, dtype=np.int64)
                for gamma in range(D):
                    v[pi * D + gamma] = c[gamma] % p
                basis.append(v)
        # reduce to a basis
        if not basis:
            return np.zeros((0, M), dtype=np.int64)
        R, piv = rref_mod(basis, p)
        return R

    def analyze(self, verbose=True, name="", print_arrays=True):
        p = self.p
        Cmat, M, pairs = self.constraint_matrix()
        R, piv = rref_mod(Cmat, p)
        T_basis = nullspace_mod(R, piv, M, p)
        S_basis = self.standard_form_basis(pairs)
        rankS = S_basis.shape[0]
        if len(T_basis) == 0:
            contained = True
        else:
            stack = np.vstack([S_basis, np.array(T_basis, dtype=np.int64) % p])
            contained = (rank_mod(stack, p) == rankS)
        res = {
            'name': name, 'p': p, 'components': self.components, 'D': self.D,
            'dimC': self.dimC, 'M': M, 'rank_constraints': R.shape[0],
            'dim_T': len(T_basis), 'dim_S': rankS, 'contained': contained,
        }
        if verbose:
            print(f"{name}: p={p}, comps={self.components}, D={self.D}, dimC={self.dimC}, "
                  f"vars={M}, rank_comm={R.shape[0]}, dim_comm_traces={len(T_basis)}, "
                  f"dim_standard={rankS}, T_subset_S={contained}")
        if not contained:
            # find w in S^perp not in rowspace(R), and q in T_basis with w.q != 0
            SR, Spiv = rref_mod(S_basis, p)
            S_null = nullspace_mod(SR, Spiv, M, p)
            w_found = None
            for w in S_null:
                if rank_mod(np.vstack([R, w.reshape(1, -1)]), p) > R.shape[0]:
                    w_found = w; break
            q_found = None
            if w_found is not None:
                for q in T_basis:
                    if int(np.dot(w_found, q)) % p != 0:
                        q_found = q; break
            res['w'] = w_found
            res['q'] = q_found
            if verbose and print_arrays:
                print("  COUNTEREXAMPLE FOUND: q in commuting traces not standard form")
                if w_found is not None:
                    print("  separator w (dot with q != 0):", w_found.tolist())
                if q_found is not None:
                    print("  q coefficients:", q_found.tolist())
        return res, T_basis, S_basis, pairs

def unit_vector(D, j):
    v = np.zeros(D, dtype=np.int64); v[j] = 1; return v

def main():
    # All characteristic != 2 cases: T (commuting traces) is contained in S (standard form).
    cases_neq2 = [
        ("M2(F3)", 3, [(2,1)]),
        ("M2(F3)xF3", 3, [(2,1),(1,1)]),
        ("M2(F3)xM2(F3)", 3, [(2,1),(2,1)]),
        ("M2(F9)", 3, [(2,2)]),
        ("M2(F9)xF3", 3, [(2,2),(1,1)]),
        ("M2(F9)xM2(F3)", 3, [(2,2),(2,1)]),
        ("M2(F3)xM3(F3)", 3, [(2,1),(3,1)]),
        ("M3(F3)", 3, [(3,1)]),
        ("M2(F3)xM2(F3)xF3", 3, [(2,1),(2,1),(1,1)]),
        ("M2(F5)", 5, [(2,1)]),
        ("M2(F5)xF5", 5, [(2,1),(1,1)]),
        ("M2(F5)xM2(F5)", 5, [(2,1),(2,1)]),
    ]
    # Characteristic 2 boundary cases: T is strictly larger than S.
    cases_char2 = [
        ("M2(F2)", 2, [(2,1)]),
        ("M2(F2)xF2", 2, [(2,1),(1,1)]),
        ("M2(F2)xM2(F2)", 2, [(2,1),(2,1)]),
        ("M2(F4)", 2, [(2,2)]),
    ]
    # Sanity check of multiply_vectors on M2(F3) against direct matrix multiplication.
    _alg = SemisimpleAlg(3, [(2,1)])
    _e = _alg.basis_index[(0,0,0,0)]  # E11
    _f = _alg.basis_index[(0,0,1,0)]  # E12
    _u = np.zeros(_alg.D, dtype=np.int64); _u[_e]=1
    _v = np.zeros(_alg.D, dtype=np.int64); _v[_f]=1
    _prod = _alg.multiply_vectors(_u, _v)
    assert _prod[_f] == 1 and int(_prod.sum()) == 1, "multiply_vectors sanity check failed"
    want = set(sys.argv[1:]) if len(sys.argv) > 1 else None
    ok_neq2 = True
    bad_char2 = 0
    print("=== characteristic != 2: commuting traces = standard form (T subset S) ===")
    for name, p, comps in cases_neq2:
        if want is not None and name not in want: continue
        alg = SemisimpleAlg(p, comps)
        res, Tb, Sb, pairs = alg.analyze(verbose=True, name=name, print_arrays=False)
        if not res['contained']:
            ok_neq2 = False
            print("  UNEXPECTED NONSTANDARD TRACE in characteristic != 2")
    if want is None or any(c[0] in want for c in cases_char2):
        print("=== characteristic 2: boundary counterexamples (T not subset S) ===")
        for name, p, comps in cases_char2:
            if want is not None and name not in want: continue
            alg = SemisimpleAlg(p, comps)
            res, Tb, Sb, pairs = alg.analyze(verbose=True, name=name, print_arrays=False)
            if res['contained']:
                print("  no counterexample in this char-2 case")
            else:
                bad_char2 += 1
    if ok_neq2:
        print("ALL_CHAR_NEQ_2_CASES_CONTAINED")
    if bad_char2 == 4:
        print("ALL_CHAR_2_BOUNDARY_CASES_HAVE_NONSTANDARD_TRACES")
    if not ok_neq2:
        sys.exit(1)

if __name__ == '__main__':
    main()
