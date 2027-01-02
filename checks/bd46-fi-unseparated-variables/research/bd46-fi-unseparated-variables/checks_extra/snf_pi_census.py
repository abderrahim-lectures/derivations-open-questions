#!/usr/bin/env python3
"""Exact integer Smith-normal-form certificates for M_2(F) multilinear
identities and central polynomials through degree 4.

For each degree d we build the full integer constraint matrix whose rows encode
evaluation on tuples of matrix units.  Smith normal form over Z determines the
rank over every field K (a diagonal entry divisible by char K drops rank).
No floating point or random data.
"""
from itertools import permutations, product
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

K = 2

def unit_prod(seq):
    r, c = divmod(seq[0], K)
    for x in seq[1:]:
        r2, c2 = divmod(x, K)
        if c != r2:
            return -1
        c = c2
    return r * K + c

def integer_rows(d, kind):
    perms = list(permutations(range(d)))
    ncols = len(perms)
    rows = []
    for tup in product(range(K*K), repeat=d):
        comp = [[0]*ncols for _ in range(K*K)]
        for pi_idx, pi in enumerate(perms):
            cell = unit_prod([tup[j] for j in pi])
            if cell >= 0:
                comp[cell][pi_idx] += 1
        if kind == 'pi':
            for cell in range(K*K):
                if any(comp[cell]):
                    rows.append(comp[cell])
        elif kind == 'central':
            for r in range(K):
                for c in range(K):
                    if r != c and any(comp[r*K+c]):
                        rows.append(comp[r*K+c])
            for r in range(1, K):
                row = [comp[r*K+r][j] - comp[0][j] for j in range(ncols)]
                if any(row):
                    rows.append(row)
    return rows, ncols

def diag_snf(rows, ncols):
    M = sp.Matrix(rows)
    S = smith_normal_form(M)
    diag = [abs(int(S[i,i])) for i in range(min(S.rows, S.cols)) if S[i,i] != 0]
    return len(rows), M.rank(), diag

def main():
    for kind in ('pi', 'central'):
        for d in range(1, 5):
            rows, ncols = integer_rows(d, kind)
            nrows, rankQ, diag = diag_snf(rows, ncols)
            assert len(diag) == rankQ
            print(f'M_2 kind={kind} degree={d}: rows={nrows} ncols={ncols} '
                  f'rank_Q={rankQ} SNF_nonzero={diag}')
            for p in (2,3,5,7,11):
                rkmodp = sum(1 for x in diag if x % p != 0)
                print(f'   mod {p}: rank={rkmodp} nullity={ncols-rkmodp}')
    print('All SNF computations completed exactly.')
    return 0

if __name__ == '__main__':
    main()

# ---- explicit central-polynomial spanning check (degree 4) ----
def _degree4_vectors():
    perms4 = list(permutations(range(4)))
    idx = {perm: i for i, perm in enumerate(perms4)}

    def parity(perm):
        inv = sum(perm[i] > perm[j] for i in range(4) for j in range(i+1, 4))
        return -1 if inv % 2 else 1

    s4 = [parity(perm) for perm in perms4]

    def C_pair(a,b,c,d):
        terms = []
        def add(A,B,C,D):
            for s1, x1 in ((1,(A,B)), (-1,(B,A))):
                for s2, x2 in ((1,(C,D)), (-1,(D,C))):
                    terms.append((s1*s2, x1+x2))
        add(a,c,b,d); add(a,d,b,c); add(b,c,a,d); add(b,d,a,c)
        v = [0]*24
        for coeff, seq in terms:
            v[idx[tuple(x-1 for x in seq)]] += coeff
        return v

    def comm_product(A,B,C,D):
        res = {}
        for s1, x1 in ((1,(A,B)), (-1,(B,A))):
            for s2, x2 in ((1,(C,D)), (-1,(D,C))):
                res[x1+x2] = res.get(x1+x2, 0) + s1*s2
        return res

    E = [0]*24
    for dct in (comm_product(1,4,2,3), comm_product(2,3,1,4)):
        for seq, coeff in dct.items():
            E[idx[tuple(x-1 for x in seq)]] += coeff

    # P_2 in characteristic 2: {Y_a,Y_b}[Y_1,Y_c] summed over the three pairs
    P2 = [0]*24
    for (a,b,c) in ((2,3,4),(2,4,3),(3,4,2)):
        # ({Ya,Yb})*(Y1Yc+YcY1) in char 2; integer vector signs irrelevant mod 2
        for seq in ((a,b,1,c),(a,b,c,1),(b,a,1,c),(b,a,c,1)):
            P2[idx[tuple(x-1 for x in seq)]] += 1

    return s4, [C_pair(1,2,3,4), C_pair(1,3,2,4), C_pair(1,4,2,3)], E, P2

def _rank_mod_p(vecs, p):
    basis = {}
    for vec in vecs:
        row = [x % p for x in vec]
        while any(row):
            piv = next(i for i, x in enumerate(row) if x)
            if piv in basis:
                fac = row[piv] * pow(basis[piv][piv], -1, p) % p
                row = [(a - fac*b) % p for a, b in zip(row, basis[piv])]
            else:
                inv = pow(row[piv], -1, p)
                basis[piv] = [x*inv % p for x in row]
                break
    return len(basis)

s4, Cs, E, P2 = _degree4_vectors()
for p in (2,3,5,7,11):
    r0 = _rank_mod_p([s4]+Cs, p)
    r1 = _rank_mod_p([s4]+Cs+[E], p)
    msg = f'central degree4 spanning ranks mod {p}: s4+C={r0}, plus E={r1}'
    if p == 2:
        msg += f', plus P2={_rank_mod_p([s4]+Cs+[E,P2],p)}'
    print(msg)
