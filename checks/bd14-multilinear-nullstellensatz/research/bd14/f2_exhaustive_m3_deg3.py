#!/usr/bin/env python3
"""
Exact exhaustive certificate over F_2 for M_3(F_2), m=3 (BD-14).

For every nonzero f in P_3(F_2) (6-dimensional, 63 forms), we find a finite
list of tuples (A,B,C) in M_3(F_2)^3 with f(A,B,C)=0 whose evaluation
constraints on g in P_3(F_2) have rank 5 = dim(span(f) perp).
Hence every g vanishing on Z(f) is a scalar multiple of f.  For f=0 the
conclusion is automatic (g itself is a polynomial identity h).  All arithmetic
is exact F_2 bit arithmetic; no randomness.
"""
from itertools import permutations

def mat_from_bits(x):
    return [[(x >> (i*3+j)) & 1 for j in range(3)] for i in range(3)]
def bits_from_mat(M):
    x = 0
    for i in range(3):
        for j in range(3):
            if M[i][j] & 1: x |= 1 << (i*3+j)
    return x
def mul(A, B):
    Am, Bm = mat_from_bits(A), mat_from_bits(B)
    C = [[0]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            s = 0
            for k in range(3): s ^= Am[i][k] & Bm[k][j]
            C[i][j] = s
    return bits_from_mat(C)

mul_tbl = [[mul(A,B) for B in range(512)] for A in range(512)]
perms = list(permutations(range(3)))

def eval_words(A,B,C):
    arr=(A,B,C); out=[]
    for p in perms:
        x = mul_tbl[arr[p[0]]][arr[p[1]]]
        x = mul_tbl[x][arr[p[2]]]
        out.append(x)
    return out

basis = [1 << (i*3+j) for i in range(3) for j in range(3)]

def map_cols_for(fmask, A, B):
    cols = []
    for C in basis:
        ws = eval_words(A,B,C)
        x = 0
        for wi in range(6):
            if (fmask >> wi) & 1: x ^= ws[wi]
        cols.append(x)
    return cols

def kernel_basis(Mcols):
    # Mcols[c] is image of basis vector c; return basis of kernel as 9-bit vectors
    rows = []
    for r in range(9):
        row = 0
        for c in range(9):
            if (Mcols[c] >> r) & 1: row |= 1 << c
        rows.append(row)
    piv = []; rank = 0
    for col in range(9):
        p = next((i for i in range(rank,9) if (rows[i] >> col) & 1), None)
        if p is None: continue
        rows[rank], rows[p] = rows[p], rows[rank]
        for i in range(9):
            if i != rank and ((rows[i] >> col) & 1): rows[i] ^= rows[rank]
        piv.append((rank, col)); rank += 1
        if rank == 9: break
    pivcols = {c for _,c in piv}
    free = [c for c in range(9) if c not in pivcols]
    ker = []
    for fc in free:
        v = 1 << fc
        for rr, c in piv:
            if (rows[rr] >> fc) & 1: v |= 1 << c
        ker.append(v)
    for v in ker:
        img = 0
        for c in range(9):
            if (v >> c) & 1: img ^= Mcols[c]
        assert img == 0
    return ker

def add_to_span(span, v):
    x = v
    for b in span:
        if (x >> (b.bit_length()-1)) & 1: x ^= b
    if x:
        span.append(x)
        span.sort(key=lambda z: z.bit_length(), reverse=True)

def constraints_from_kernel(A,B,ker):
    out = []
    for C in ker:
        ws = eval_words(A,B,C)
        for r in range(9):
            v = 0
            for wi in range(6):
                if (ws[wi] >> r) & 1: v |= 1 << wi
            if v: out.append(v)
    return out

def check_form(fmask):
    span = []
    pairs = 0
    for A in range(512):
        for B in range(512):
            pairs += 1
            Mcols = map_cols_for(fmask, A, B)
            ker = kernel_basis(Mcols)
            if ker:
                for v in constraints_from_kernel(A,B,ker):
                    add_to_span(span, v)
            if len(span) == 5:
                # verify span = fmask^\perp
                for b in span:
                    assert (bin(b & fmask).count('1') % 2) == 0
                return pairs, span
    raise AssertionError(f"rank {len(span)} < 5 for fmask {fmask}")

def main():
    worst = 0
    for fmask in range(1,64):
        pairs, span = check_form(fmask)
        assert len(span) == 5
        worst = max(worst, pairs)
    print("F2 M3 m=3 exhaustive certificate: all 63 nonzero f in P_3(F_2) checked.")
    print("For each f, accumulated zero-tuple constraints span f^perp (dimension 5).")
    print("Max (A,B) pairs examined before rank 5:", worst)
    print("Therefore every g vanishing on Z(f) is lambda*f; f=0 is automatic.")
    print("PASS")

if __name__ == '__main__':
    main()
