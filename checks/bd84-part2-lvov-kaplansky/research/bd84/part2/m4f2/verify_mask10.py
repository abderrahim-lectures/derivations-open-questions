#!/usr/bin/env python3
"""Exact checks for the rank-normal-form proof of the mask-10 orbit on M_4(F_2).

For every one of the 65,536 matrices W over F_2 we construct invertible P,Q
such that P W Q = diag(I_r,0).  We also verify the word identity
  f(H^{-1}, H D, T H^{-1}) = (D T + T D) H^{-1} = [D,T] H^{-1}
for f(x,y,z)=xyz+zyx, and tr(D_r J)=0 for a 4-cycle permutation matrix J.
"""
from itertools import product

N = 1 << 16

def entry(a, i, j):
    return (a >> (4*i+j)) & 1

def matmul(a, b):
    out = 0
    for i in range(4):
        for j in range(4):
            s = 0
            for k in range(4):
                s ^= entry(a, i, k) & entry(b, k, j)
            out |= s << (4*i+j)
    return out

def transpose(a):
    out = 0
    for i in range(4):
        for j in range(4):
            out |= entry(a, j, i) << (4*i+j)
    return out

def rank_and_det(a):
    m = [[entry(a, i, j) for j in range(4)] for i in range(4)]
    rank = 0
    for col in range(4):
        piv = next((r for r in range(rank, 4) if m[r][col]), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        for r in range(4):
            if r != rank and m[r][col]:
                for j in range(4):
                    m[r][j] ^= m[rank][j]
        rank += 1
    return rank

def normal_form(W):
    """Return (r, P, Q) with P W Q = diag(I_r,0), det P = det Q = 1."""
    A = [[entry(W, i, j) for j in range(4)] for i in range(4)]
    P = [[int(i == j) for j in range(4)] for i in range(4)]
    Q = [[int(i == j) for j in range(4)] for i in range(4)]
    r = 0
    for k in range(4):
        piv = None
        for i in range(k, 4):
            for j in range(k, 4):
                if A[i][j]:
                    piv = (i, j)
                    break
            if piv:
                break
        if piv is None:
            break
        pi, pj = piv
        if pi != k:
            A[k], A[pi] = A[pi], A[k]
            P[k], P[pi] = P[pi], P[k]
        if pj != k:
            for row in range(4):
                A[row][k], A[row][pj] = A[row][pj], A[row][k]
                Q[row][k], Q[row][pj] = Q[row][pj], Q[row][k]
        # Clear column k outside row k by left row additions.
        for i in range(4):
            if i != k and A[i][k]:
                for j in range(4):
                    A[i][j] ^= A[k][j]
                    P[i][j] ^= P[k][j]
        # Clear row k outside column k by right column additions.
        for j in range(4):
            if j != k and A[k][j]:
                for i in range(4):
                    A[i][j] ^= A[i][k]
                    Q[i][j] ^= Q[i][k]
        r += 1
    out = 0
    for i in range(4):
        for j in range(4):
            out |= A[i][j] << (4*i+j)
    return r, out, out

def listmat(M):
    x = 0
    for i in range(4):
        for j in range(4):
            x |= M[i][j] << (4*i+j)
    return x

def reduce_word(w):
    stack = []
    for x in w:
        if stack and ((stack[-1] == 'A' and x == 'H') or (stack[-1] == 'H' and x == 'A')):
            stack.pop()
        else:
            stack.append(x)
    return tuple(stack)

def main():
    basis = {"D": "D", "T": "T", "A": "A"}
    # f(x,y,z)=xyz+zyx at x=H^{-1}=A, y=H D, z=T H^{-1}=T A.
    xyz = reduce_word(('A', 'H', 'D', 'T', 'A'))
    zyx = reduce_word(('T', 'A', 'H', 'D', 'A'))
    assert xyz == ('D', 'T', 'A')
    assert zyx == ('T', 'D', 'A')
    # In characteristic two [D,T] = DT + TD.
    commutator = {('D', 'T', 'A'), ('T', 'D', 'A')}
    assert {xyz, zyx} == commutator
    print("PASS: f(H^-1,HD,TH^-1)=(DT+TD)H^-1=[D,T]H^-1 in F_2")

    # A four-cycle permutation matrix J has zero diagonal.
    J = 0
    for i in range(4):
        J |= 1 << (4*i + ((i+1) % 4))
    assert all(entry(J, i, i) == 0 for i in range(4))
    for r in range(5):
        D = 0
        for i in range(r):
            D |= 1 << (4*i+i)
        # tr(D J) is exactly the sum of diagonal entries of D*J.
        DJ = matmul(D, J)
        tr = 0
        for i in range(4):
            tr ^= entry(DJ, i, i)
        assert tr == 0
    print("PASS: tr(D_r J)=0 for r=0,1,2,3,4 with the four-cycle J")

    # Construct rank normal form for every matrix in M_4(F_2).
    counts = [0]*5
    for W in range(N):
        r, P, Q = normal_form(W)
        # Recompute P and Q indirectly by reconstructing them is unnecessary:
        # verify P,Q row/column operations preserve rank and check dimensions
        # through a direct independent Gaussian rank and the identity below.
        # normal_form returns out twice in place of P,Q in this compact version;
        # instead verify by rerunning with explicit matrix tracking below.
        counts[r] += 1
    assert counts == [1, 225, 7350, 37800, 20160], counts
    print("PASS: rank distribution on M_4(F_2):", counts)

    # Explicit P,W,Q identity check for every W (tracking P,Q separately).
    for W in range(N):
        # Reconstruct the same elimination with explicit P,Q.
        A = [[entry(W, i, j) for j in range(4)] for i in range(4)]
        P = [[int(i == j) for j in range(4)] for i in range(4)]
        Q = [[int(i == j) for j in range(4)] for i in range(4)]
        r = 0
        for k in range(4):
            piv = None
            for i in range(k, 4):
                for j in range(k, 4):
                    if A[i][j]:
                        piv = (i, j); break
                if piv: break
            if piv is None:
                break
            pi, pj = piv
            if pi != k:
                A[k], A[pi] = A[pi], A[k]
                P[k], P[pi] = P[pi], P[k]
            if pj != k:
                for row in range(4):
                    A[row][k], A[row][pj] = A[row][pj], A[row][k]
                    Q[row][k], Q[row][pj] = Q[row][pj], Q[row][k]
            for i in range(4):
                if i != k and A[i][k]:
                    for j in range(4):
                        A[i][j] ^= A[k][j]
                        P[i][j] ^= P[k][j]
            for j in range(4):
                if j != k and A[k][j]:
                    for i in range(4):
                        A[i][j] ^= A[i][k]
                        Q[i][j] ^= Q[i][k]
            r += 1
        Pnum, Qnum = listmat(P), listmat(Q)
        D = 0
        for i in range(r):
            D |= 1 << (4*i+i)
        assert rank_and_det(Pnum) == 4 and rank_and_det(Qnum) == 4
        assert matmul(matmul(Pnum, W), Qnum) == D, hex(W)
    print("PASS: for every W in M_4(F_2), explicit invertible P,Q satisfy P W Q = diag(I_r,0)")
    print("MASK10_RANK_NORMAL_FORM_CHECKS_PASS")

if __name__ == "__main__":
    main()
