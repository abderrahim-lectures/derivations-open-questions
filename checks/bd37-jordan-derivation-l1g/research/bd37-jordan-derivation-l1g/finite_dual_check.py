#!/usr/bin/env python3
"""Exact rational checker for Jordan/derivation maps A -> A* on finite models.

Basis convention: e_i e_j = sum_k mult[i][j][k] e_k; dual basis f_k.
D(e_a) = sum_b d[a,b] f_b.  All equations are linear over QQ.
"""
from itertools import product
import sympy as sp


def equations(mult, kind):
    n = len(mult)
    d = sp.symbols("d0:%d" % (n*n))
    def D(a, b):
        return d[a*n+b]
    eqs = []
    if kind == "jordan":
        # The polarized identity on basis pairs is necessary: checking only
        # squares of basis vectors misses all mixed terms.
        for a, b, z in product(range(n), repeat=3):
            expr = sum((mult[a][b][k]+mult[b][a][k])*D(k, z) for k in range(n))
            expr -= sum(D(a, k)*(mult[b][z][k]+mult[z][b][k]) for k in range(n))
            expr -= sum(D(b, k)*(mult[a][z][k]+mult[z][a][k]) for k in range(n))
            eqs.append(sp.expand(expr))
    elif kind == "derivation":
        for a, b, z in product(range(n), repeat=3):
            expr = sum(mult[a][b][k]*D(k, z) for k in range(n))
            expr -= sum(D(a, k)*mult[b][z][k] for k in range(n))
            expr -= sum(D(b, k)*mult[z][a][k] for k in range(n))
            eqs.append(sp.expand(expr))
    else:
        raise ValueError(kind)
    return d, eqs


def nullspace(eqs, variables):
    M, _ = sp.linear_eq_to_matrix(eqs, variables)
    return M.nullspace()


def analyze(name, mult):
    n = len(mult)
    variables, je = equations(mult, "jordan")
    _, de = equations(mult, "derivation")
    J = nullspace(je, variables)
    # Derivation equations restricted to the Jordan solution space.
    if J:
        Q = sp.Matrix.hstack(*J)
        coords = sp.symbols("c0:%d" % len(J))
        restricted = [sp.expand(e.subs(dict(zip(variables, Q*sp.Matrix(coords)))))
                      for e in de]
        R = nullspace(restricted, list(coords))
    else:
        Q = sp.zeros(n*n, 0)
        R = []
    proper_dim = len(J)-len(R)
    print(f"{name}: dim={n}, Jordan dim={len(J)}, derivation dim={len(R)}, proper quotient dim={proper_dim}")
    if proper_dim:
        # Pick a Jordan solution not satisfying all derivation equations.
        for j, vec in enumerate(J):
            vals = dict(zip(variables, vec))
            if any(sp.simplify(e.subs(vals)) != 0 for e in de):
                print("  proper certificate column", j, ":", list(vec))
                for idx, e in enumerate(de):
                    value = sp.simplify(e.subs(vals))
                    if value:
                        print("  first nonzero derivation equation index/value:", idx, value)
                        break
                break
    return len(J), len(R)


def matrix_algebra(n):
    N = n*n
    def idx(i, j): return i*n+j
    mult = [[[0]*N for _ in range(N)] for _ in range(N)]
    for i, j, k, l in product(range(n), repeat=4):
        if j == k:
            mult[idx(i,j)][idx(k,l)][idx(i,l)] = 1
    return mult


def upper_triangular(n):
    pairs = [(i,j) for i in range(n) for j in range(i,n)]
    N = len(pairs)
    pos = {p:i for i,p in enumerate(pairs)}
    mult = [[[0]*N for _ in range(N)] for _ in range(N)]
    for (i,j),(k,l) in product(pairs, repeat=2):
        if j == k:
            mult[pos[i,j]][pos[k,l]][pos[i,l]] = 1
    return mult


def custom_algebra(n, products):
    mult = [[[0]*n for _ in range(n)] for _ in range(n)]
    for (i,j), terms in products.items():
        for k, value in terms.items():
            mult[i][j][k] = sp.Rational(value)
    return mult


def unitization(mult):
    """Adjoin a new basis vector e_0 as a strict identity."""
    n = len(mult)
    out = [[[0]*(n+1) for _ in range(n+1)] for _ in range(n+1)]
    for i in range(n+1):
        out[0][i][i] = 1
        out[i][0][i] = 1
    for i, j, k in product(range(n), repeat=3):
        out[i+1][j+1][k+1] = mult[i][j][k]
    return out


if __name__ == "__main__":
    analyze("M2(C)", matrix_algebra(2))
    analyze("T2(C)", upper_triangular(2))
    analyze("T3(C)", upper_triangular(3))
    # Basis a,b,c with a^2=b^2=0, ab=c, ba=-c, all other products zero.
    analyze("3d anticommutative nilpotent", custom_algebra(3, {
        (0,1): {2:1}, (1,0): {2:-1}
    }))
    analyze("unitization of 3d anticommutative nilpotent", unitization(custom_algebra(3, {
        (0,1): {2:1}, (1,0): {2:-1}
    })))
    # Commutative algebra C[x]/(x^3), basis 1,x,x^2.
    analyze("C[x]/(x^3)", custom_algebra(3, {
        (0,0): {0:1}, (0,1): {1:1}, (1,0): {1:1}, (0,2): {2:1}, (2,0): {2:1},
        (1,1): {2:1}, (1,2): {0:0}, (2,1): {0:0}, (2,2): {0:0}
    }))
