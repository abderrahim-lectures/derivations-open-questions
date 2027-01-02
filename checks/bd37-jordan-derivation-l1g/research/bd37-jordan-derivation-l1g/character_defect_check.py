#!/usr/bin/env python3
"""Exact certificates for the scalar character-defect recurrence.

For a unital finite model with augmentation epsilon (the coefficient of the
adjoined unit), select Jordan solutions whose derivation defect is a scalar
multiple of epsilon.  Verify
    c(x^n,z) = n epsilon(x)^(n-1) c(x,z)
for every basis x,z and n=1,...,5, with exact rational arithmetic.
This checks only the algebraic recurrence, not the L1 norm estimate.
"""
from itertools import product
import sympy as sp
import finite_dual_check as f


def vector_power(mult, x, n):
    N = len(mult)
    result = [sp.Rational(0)]*N
    result[0] = sp.Rational(1)  # all models here are unital with unit e_0
    for _ in range(n):
        new = [sp.Rational(0)]*N
        for i, j, k in product(range(N), repeat=3):
            new[k] += result[i]*x[j]*mult[i][j][k]
        result = [sp.expand(v) for v in new]
    return result


def check_model(name, mult):
    N = len(mult)
    variables, je = f.equations(mult, "jordan")
    J = f.nullspace(je, variables)
    selected = 0
    for index, vec in enumerate(J):
        values = dict(zip(variables, vec))
        c = {}
        scalar_defect = True
        for a, b, z in product(range(N), repeat=3):
            expr = sum(mult[a][b][k]*variables[k*N+z] for k in range(N))
            expr -= sum(variables[a*N+k]*mult[b][z][k] for k in range(N))
            expr -= sum(variables[b*N+k]*mult[z][a][k] for k in range(N))
            value = sp.simplify(expr.subs(values))
            if z == 0:
                c[a,b] = value
            elif value != 0:
                scalar_defect = False
        if not scalar_defect:
            continue
        selected += 1
        for a, z, n in product(range(N), range(N), range(1, 6)):
            x = [sp.Rational(int(i == a)) for i in range(N)]
            zz = [sp.Rational(int(i == z)) for i in range(N)]
            xn = vector_power(mult, x, n)
            lhs = sp.expand(sum(xn[i]*zz[j]*c[i,j]
                                for i, j in product(range(N), repeat=2)))
            epsilon_x = x[0]
            base = sum(x[i]*zz[j]*c[i,j]
                       for i, j in product(range(N), repeat=2))
            rhs = sp.expand(n*epsilon_x**(n-1)*base)
            if sp.simplify(lhs-rhs) != 0:
                raise AssertionError((name, index, a, z, n, lhs, rhs))
    print(f"{name}: recurrence verified for {selected} scalar-character Jordan solutions")


if __name__ == "__main__":
    u1 = f.custom_algebra(3, {(0,1): {2:1}, (1,0): {2:-1}})
    check_model("unitization of anticommutative nilpotent", f.unitization(u1))
    u2 = f.custom_algebra(4, {(0,1): {2:1}, (1,0): {3:1}})
    check_model("unitization with independent ab and ba", f.unitization(u2))
