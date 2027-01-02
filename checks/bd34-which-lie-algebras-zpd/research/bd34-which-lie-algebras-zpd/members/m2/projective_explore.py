"""Exact checks for projective matrix Lie algebras pgl_n and psl_n."""
import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../research/bd34-which-lie-algebras-zpd')))
from zpd_core import Field, LieAlgebra, nullspace
from matrix_explore import exhaustive_span_K, decide, matrix_basis


def pgl(n, p, psl=False):
    """Basis e_ij for all (i,j) except (n-1,n-1), modulo scalar I."""
    F = Field('mod', p)
    labels = [(i, j) for i in range(n) for j in range(n) if (i, j) != (n-1, n-1)]
    if psl:
        # sl_n / (sl_n cap F I): nicer to pick a basis of sl_n, then quotient.
        # Build sl_n basis first (lists of matrices), then quotient by I if I in sl_n.
        # Here assume n % p == 0 so I in sl_n.
        mats = []
        for i in range(n-1):
            M = [[0]*n for _ in range(n)]
            M[i][i] = 1; M[n-1][n-1] = -1
            mats.append(M)
        for i in range(n):
            for j in range(n):
                if i != j:
                    M = [[0]*n for _ in range(n)]
                    M[i][j] = 1
                    mats.append(M)
        # quotient by I: replace last maybe; select basis complement by dropping one basis vector
        # We need a Lie basis complement mod I. Use coordinate vectors in sl_n and eliminate I.
        d = len(mats)  # n^2-1
        # vectorize
        vecs = [[M[i][j] % p for i in range(n) for j in range(n)] for M in mats]
        Ivec = [1 if i//n == i%n else 0 for i in range(n*n)]
        # find coordinates of I in sl basis
        # generalized solve
        from matrix_explore import flatten_span_basis
        # just construct quotient by selecting pivot complement:
        # Find one mat whose coefficient in I is nonzero, then express others modulo.
        # Since I = sum_i Eii, in basis first n-1 are Eii-E_nn, sum = I - n E_nn; and char p|n -> sum = I.
        assert n % p == 0
        # I = sum of first n-1 basis mats (in sl basis)
        # Drop last of first n-1? Any with nonzero coefficient: drop mat index n-2 perhaps.
        keep_idx = [k for k in range(d) if k != n-2]
        kept_mats = [mats[k] for k in keep_idx]
        # In quotient I=0, dropped mat m_drop = - sum_{k<n-2} mats[k] (since coefficients all 1)
        # Build LieAlgebra structure constants by coordinates modulo I.
        # Instead we can use generic quotient coordinate function.
        # Map an n x n matrix X in sl_n to coordinates in kept basis modulo I:
        # Express X = sum c_k mats[k]; then quotient coords: for k in kept, c_k -? relation mats[drop] = -sum_{k<n-2} mats[k].
        # Need coordinate extraction.
        # Use rref tracking as in lie_from_matrices.
        rows = [[mats[k][i][j] % p for i in range(n) for j in range(n)] for k in range(d)]
        aug = [rows[k][:] + [1 if r == k else 0 for r in range(d)] for k in range(d)]
        pivots = []; r = 0
        for c in range(n*n):
            if r >= d: break
            piv = next((ii for ii in range(r, d) if aug[ii][c] % p), None)
            if piv is None: continue
            aug[r], aug[piv] = aug[piv], aug[r]
            inv = pow(aug[r][c] % p, p-2, p)
            aug[r] = [(x*inv) % p for x in aug[r]]
            for ii in range(d):
                if ii != r and aug[ii][c] % p:
                    fac = aug[ii][c] % p
                    aug[ii] = [(aug[ii][j] - fac*aug[r][j]) % p for j in range(n*n + d)]
            pivots.append(c); r += 1
        assert len(pivots) == d

        def coords_full(M):
            v = [M[i][j] % p for i in range(n) for j in range(n)]
            out = [0]*d
            for rr, c in enumerate(pivots):
                vc = v[c] % p
                if vc:
                    for k in range(d):
                        out[k] = (out[k] + vc * aug[rr][n*n+k]) % p
            return out

        dim = d-1
        brackets = [[[0]*dim for _ in range(dim)] for _ in range(dim)]
        # matrices for kept basis
        for a in range(dim):
            A = kept_mats[a]
            for b in range(dim):
                B = kept_mats[b]
                C = [[0]*n for _ in range(n)]
                for i in range(n):
                    for j in range(n):
                        s = 0
                        for k in range(n):
                            s += A[i][k]*B[k][j] - B[i][k]*A[k][j]
                        C[i][j] = s % p
                cf = coords_full(C)
                # quotient relation: dropped index n-2; c_kept - c_drop? mats_drop + sum_{k<n-2} mats[k] = I=0
                # so c_drop mats_drop = -c_drop sum_{k<n-2} mats[k].
                cd = cf[n-2]
                qc = []
                ki = 0
                for k in range(d):
                    if k == n-2: continue
                    val = cf[k]
                    if k < n-2:
                        val = (val - cd) % p
                    qc.append(val)
                brackets[a][b] = qc
        L = LieAlgebra(F, dim, brackets, f'psl_{n}_{p}')
        return L
    else:
        # pgl: basis labels; express E_{n-1,n-1} = -sum_{i<n-1} E_ii modulo I
        idx = {lab: k for k, lab in enumerate(labels)}
        dim = len(labels)

        def add_E(out, i, j, coeff):
            coeff %= p
            if coeff == 0: return
            if (i, j) != (n-1, n-1):
                out[idx[(i, j)]] = (out[idx[(i, j)]] + coeff) % p
            else:
                # E_nn = - sum_{r<n-1} E_rr
                for r in range(n-1):
                    out[idx[(r, r)]] = (out[idx[(r, r)]] - coeff) % p

        brackets = [[[0]*dim for _ in range(dim)] for _ in range(dim)]
        for a, (i, j) in enumerate(labels):
            for b, (k, l) in enumerate(labels):
                # [Eij,Ekl] = delta_jk E_il - delta_li E_kj
                out = [0]*dim
                if j == k:
                    add_E(out, i, l, 1)
                if l == i:
                    add_E(out, k, j, -1)
                brackets[a][b] = out
        return LieAlgebra(F, dim, brackets, f'pgl_{n}_{p}')


def test_quotients():
    tests = [
        ('pgl', 2, 2), ('pgl', 2, 3),
        ('psl', 2, 2),      # sl2/(I), I trace 0 in char2; dim 2? wait sl2 dim3 /I dim2
        ('psl', 3, 3),
        ('pgl', 3, 3),
    ]
    for kind, n, p in tests:
        L = pgl(n, p, psl=(kind == 'psl'))
        ok, msg = L.check_lie()
        print(kind, n, p, 'dim', L.n, 'lie', ok, msg, flush=True)
        if not ok: continue
        if p ** L.n > 100000:
            print('  skip enumeration', p**L.n); continue
        mp = L.M_prime_basis()
        rk, sk = exhaustive_span_K(L)
        print('  dim_M', len(mp), 'dim_spanK', rk, 'zpd', len(mp) == rk, flush=True)


if __name__ == '__main__':
    test_quotients()
