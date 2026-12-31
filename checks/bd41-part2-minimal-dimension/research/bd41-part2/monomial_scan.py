"""Exhaustive exact scan of unital monomial algebras over F_p.

A finite-dimensional unital monomial algebra is F<X>/I with I a monomial ideal;
the image of the free monoid is a finite subword-closed set W containing 1,
and basis multiplication is concatenation when the concatenation lies in W
and 0 otherwise.  We enumerate all such W with |W| <= 9 for |X| = 2, 3.
"""
from __future__ import annotations
import itertools, json, sys, time
import numpy as np

def all_words(alpha, maxlen=8):
    out = []
    for L in range(1, maxlen + 1):
        for t in itertools.product(alpha, repeat=L):
            out.append(''.join(t))
    return out

def proper_subwords(w):
    L = len(w)
    return {w[i:j] for i in range(L) for j in range(i + 1, L + 1)
            if not (i == 0 and j == L)}

def enumerate_word_sets(alpha, maxdim=9):
    """All subword-closed W containing '' with |W| <= maxdim, grouped by size."""
    ws = all_words(alpha, maxdim - 1)
    sub = {w: proper_subwords(w) for w in ws}
    level = {frozenset([''])}
    yield 1, level
    for k in range(1, maxdim):
        nxt = set()
        for W in level:
            for w in ws:
                if len(w) > k or w in W:
                    continue
                if sub[w] <= W:
                    nxt.add(W | {w})
        level = nxt
        yield k + 1, level

def mul_table(W, idx):
    d = len(W)
    mult = np.zeros((d, d, d), dtype=np.int64)
    for i, u in enumerate(W):
        for j, v in enumerate(W):
            w = u + v
            if w in idx:
                mult[i, j, idx[w]] = 1
    return mult

def check_word_set(W, p):
    """Return None if C(A) subset span(S(A)), else a certificate dict."""
    W = sorted(W, key=lambda w: (len(w), w))
    d = len(W)
    idx = {w: i for i, w in enumerate(W)}
    mult = mul_table(W, idx)
    N = p ** d
    # all elements as coordinate matrix (little-endian)
    X = np.empty((N, d), dtype=np.int64)
    r = np.arange(N, dtype=np.int64)
    for i in range(d):
        X[:, i] = (r // (p ** i)) % p
    # square z*z: sum_{i,j} X_ai X_aj mult[i,j]
    sq = np.zeros((N, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            c = mult[i, j]
            if not c.any():
                continue
            coeff = (X[:, i] * X[:, j]) % p
            k = int(np.nonzero(c)[0][0])
            sq[:, k] = (sq[:, k] + coeff) % p
    S = ~sq.any(axis=1)
    # span of S
    rows = X[S].copy()
    # incremental rref
    A = np.zeros((0, d), dtype=np.int64)
    for st in range(0, rows.shape[0], 5000):
        B = np.vstack([A, rows[st:st+5000]])
        A = rref(B, p, d)
        if A.shape[0] == d:
            break
    # basis commutators
    comm = []
    for i in range(d):
        for j in range(i + 1, d):
            v = (mult[i, j] - mult[j, i]) % p
            if v.any():
                comm.append(v)
    if len(comm) == 0:
        return None
    CB = rref(np.array(comm, dtype=np.int64) % p, p, d)
    # check all span(C) inside span(S)
    if A.shape[0] == d:
        return None
    # find functional phi vanishing on rows of A but nonzero on some commutator
    null_basis = nullspace_basis(A, p, d)
    phi = None
    for nb in null_basis:
        for c in CB:
            if int(np.dot(nb, c) % p) != 0:
                phi = nb
                break
        if phi is not None:
            break
    if phi is None:
        return None
    # verify phi vanishes on all registered S elements exactly
    vals = (X[S] @ phi) % p
    assert not vals.any()
    # find basis pair (i,j) with phi([e_i,e_j]) != 0 and record
    pair = None
    for i in range(d):
        for j in range(i + 1, d):
            v = (mult[i, j] - mult[j, i]) % p
            if np.any(v) and int(np.dot(phi, v) % p) != 0:
                pair = (i, j)
                break
        if pair: break
    return {
        'p': p, 'dim': d, 'W': W, 'phi': phi.tolist(),
        'pair': [W[pair[0]], W[pair[1]]],
        'phi_comm': int(np.dot(phi, (mult[pair[0], pair[1]] - mult[pair[1], pair[0]]) % p) % p),
        'spanS_dim': int(A.shape[0]), 'comm_dim': int(CB.shape[0]),
        'S_count': int(S.sum()),
    }

def rref(rows, p, d):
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
    # remove zero rows
    keep = [i for i in range(piv) if A[i].any()]
    return A[keep]

def nullspace_basis(A, p, d):
    """Basis of {phi in F_p^d : phi . a = 0 for all rows a of A}."""
    A = np.asarray(A, dtype=np.int64) % p
    if A.shape[0] == 0:
        return [np.eye(d, dtype=np.int64)[i] for i in range(d)]
    M = A.copy()
    r = M.shape[0]
    pivcols = []
    piv = 0
    for col in range(d):
        if piv >= r:
            break
        nz = np.nonzero(M[piv:, col])[0]
        if len(nz) == 0:
            continue
        rr = piv + int(nz[0])
        if rr != piv:
            M[[piv, rr]] = M[[rr, piv]]
        inv = pow(int(M[piv, col]), -1, p)
        M[piv] = (M[piv] * inv) % p
        for r2 in range(r):
            if r2 != piv and M[r2, col] != 0:
                M[r2] = (M[r2] - int(M[r2, col]) * M[piv]) % p
        pivcols.append(col)
        piv += 1
    free_cols = [c for c in range(d) if c not in pivcols]
    basis = []
    for free in free_cols:
        phi = np.zeros(d, dtype=np.int64)
        phi[free] = 1
        for row, pc in enumerate(pivcols):
            phi[pc] = (-int(M[row, free])) % p
        assert not ((A @ phi) % p).any()
        basis.append(phi)
    return basis

def main():
    maxdim = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    results = {}
    found = []
    t0 = time.time()
    for alpha_name, alpha in [('2gen', ('x', 'y')), ('3gen', ('x', 'y', 'z'))]:
        per_dim = {}
        for d, level in enumerate_word_sets(alpha, maxdim):
            if d < 2:
                continue
            t = time.time()
            hits = []
            for W in level:
                for p in (2, 3):
                    cert = check_word_set(W, p)
                    if cert is not None:
                        hits.append(cert)
                        found.append(cert)
            per_dim[d] = {'word_sets': len(level), 'counterexamples': len(hits),
                          'sec': round(time.time() - t, 2)}
            print(alpha_name, 'dim', d, 'sets', len(level), 'hits', len(hits),
                  'sec', per_dim[d]['sec'], flush=True)
            results[f'{alpha_name}_dim{d}'] = per_dim[d]
        print(alpha_name, 'done', time.time() - t0, flush=True)
    out = {'maxdim': maxdim, 'results': results, 'counterexamples': found}
    with open('research/bd41-part2/monomial_scan_result.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('TOTAL counterexamples:', len(found))
    print('elapsed', round(time.time() - t0, 1))

if __name__ == '__main__':
    main()
