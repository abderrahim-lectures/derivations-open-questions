#!/usr/bin/env python3
"""Exact counterexample to Herstein's Problem 3 (BD-71) in characteristic 2.

Herstein 1961, Problem 3, p. 529 asks: is every Lie derivation of a simple
ring a derivation plus an additive map into the centre?  The answer is no.
The simple ring R = M_2(F_2) has the Lie derivation

    D(E_21) = E_12,   D(E_11) = D(E_12) = D(E_22) = 0.

If a Lie derivation d is delta + tau with delta a derivation and tau an
additive map into the centre Z(R) = F_2 I, then tau([x, y]) = 0 for all
x, y: apply the Lie derivation identity to d([x, y]).  So the space of
derivations plus admissible central maps is Der + Cent, where Cent is the
space of maps tau(X) = l(X) I with l additive and l([R, R]) = 0.  Over
F_2 every additive map is F_2-linear.  This script computes the dimensions
of Lie, Der and Cent exactly and checks that D is a Lie derivation outside
Der + Cent.

All arithmetic is exact over F_2; standard library only.
"""
from itertools import product

P = 2
BASIS = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
I2 = (1, 0, 0, 1)


def mul(a, b):
    return ((a[0] * b[0] + a[1] * b[2]) % P,
            (a[0] * b[1] + a[1] * b[3]) % P,
            (a[2] * b[0] + a[3] * b[2]) % P,
            (a[2] * b[1] + a[3] * b[3]) % P)


def comm(a, b):
    ab, ba = mul(a, b), mul(b, a)
    return tuple((x - y) % P for x, y in zip(ab, ba))


def add(a, b):
    return tuple((x + y) % P for x, y in zip(a, b))


def rank(rows, ncols):
    a = [[x % P for x in row] for row in rows if any(x % P for x in row)]
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(a)) if a[i][c]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        for i in range(len(a)):
            if i != r and a[i][c]:
                a[i] = [(x - y) % P for x, y in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def nullspace(rows, ncols):
    a = [[x % P for x in row] for row in rows]
    m = len(a)
    pivots, r = [], 0
    for c in range(ncols):
        piv = next((i for i in range(r, m) if a[i][c]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        for i in range(m):
            if i != r and a[i][c]:
                a[i] = [(x - y) % P for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(ncols) if c not in pivots]
    out = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, c in enumerate(pivots):
            v[c] = a[i][f] % P
        out.append(v)
    return out


BRACKET = [[comm(BASIS[i], BASIS[j]) for j in range(4)] for i in range(4)]
PRODUCT = [[mul(BASIS[i], BASIS[j]) for j in range(4)] for i in range(4)]


def lie_derivations():
    eqs = []
    for a in range(4):
        for b in range(4):
            for t in range(4):
                row = [0] * 16
                for k in range(4):
                    row[t * 4 + k] = (row[t * 4 + k] + BRACKET[a][b][k]) % P
                for i in range(4):
                    row[i * 4 + a] = (row[i * 4 + a] - BRACKET[i][b][t]) % P
                for j in range(4):
                    row[j * 4 + b] = (row[j * 4 + b] - BRACKET[a][j][t]) % P
                eqs.append(row)
    return nullspace(eqs, 16)


def derivations():
    eqs = []
    for a in range(4):
        for b in range(4):
            prod = PRODUCT[a][b]
            for t in range(4):
                row = [0] * 16
                for k in range(4):
                    row[t * 4 + k] = (row[t * 4 + k] + prod[k]) % P
                for i in range(4):
                    row[i * 4 + a] = (row[i * 4 + a] - PRODUCT[i][b][t]) % P
                for j in range(4):
                    row[j * 4 + b] = (row[j * 4 + b] - PRODUCT[a][j][t]) % P
                eqs.append(row)
    return nullspace(eqs, 16)


def inner_derivations():
    # ad_A as the map on basis: column j = coordinates of [A, E_j]
    out = []
    for A in BASIS:
        out.append([comm(A, BASIS[j])[i] for i in range(4) for j in range(4)])
    return out


def central_maps():
    # l: R -> F_2 additive with l([R, R]) = 0; tau(X) = l(X) I.
    comm_rows = []
    for i in range(4):
        for j in range(4):
            comm_rows.append(list(BRACKET[i][j]))
    ann = nullspace(comm_rows, 4)
    maps = []
    for l in ann:
        m = [0] * 16
        for j in range(4):
            if l[j] % P:
                for i in range(4):
                    if I2[i]:
                        m[i * 4 + j] = 1
        maps.append(m)
    return maps


def apply_map(vec, j):
    return tuple(vec[i * 4 + j] for i in range(4))


def main():
    lie = lie_derivations()
    der = derivations()
    inner = inner_derivations()
    cent = central_maps()
    dim_lie = rank(lie, 16)
    dim_der = rank(der, 16)
    dim_inner = rank(inner, 16)
    dim_cent = rank(cent, 16)
    sum_space = [list(v) for v in der] + [list(v) for v in cent]
    dim_sum = rank(sum_space, 16)

    witness = [0] * 16
    witness[1 * 4 + 2] = 1  # D(E_21) = E_12; matrix index (output)*4 + input

    # Every F_2-linear map is additive.  Check the matrix encoding row by row.
    for j in range(4):
        img = apply_map(witness, j)
        col = [(img[i]) % P for i in range(4)]
        assert col == [witness[i * 4 + j] for i in range(4)]
    lie_identity = True
    for a in range(4):
        for b in range(4):
            lhs = [0] * 4
            for k in range(4):
                if BRACKET[a][b][k]:
                    img = apply_map(witness, k)
                    for t in range(4):
                        lhs[t] ^= img[t]
            rhs = [0] * 4
            t1 = comm(apply_map(witness, a), BASIS[b])
            t2 = comm(BASIS[a], apply_map(witness, b))
            for t in range(4):
                rhs[t] = (t1[t] + t2[t]) % P
            if tuple(lhs) != tuple(rhs):
                lie_identity = False
    in_lie = any(v == witness for v in lie)
    dim_sum_w = rank(sum_space + [witness], 16)
    in_sum = dim_sum_w == dim_sum
    is_derivation = any(v == witness for v in der)
    print("BD-71 (Herstein 1961, Problem 3) counterexample in M_2(F_2)")
    print("dim Lie derivations =", dim_lie)
    print("dim derivations =", dim_der, "(dim inner =", dim_inner, ")")
    print("dim central maps vanishing on commutators =", dim_cent)
    print("dim Der + Cent =", dim_sum)
    print("witness D: D(E_21) = E_12, D of the other matrix units = 0")
    print("D in Lie derivation space:", in_lie, "(identity holds on all basis pairs:", lie_identity, ")")
    print("D is a derivation:", is_derivation)
    print("D in Der + Cent:", in_sum, "(rank with D:", dim_sum_w, ")")
    ok = (dim_lie == 7 and dim_der == 3 and dim_inner == 3 and dim_cent == 1
          and dim_sum == 4 and lie_identity and in_lie and not is_derivation
          and not in_sum)
    print("BD-71 COUNTEREXAMPLE VERIFIED" if ok else "BD-71 CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
