#!/usr/bin/env python3
"""Exact certificate for the M_2(K) symmetric 4-linear (9.6) classification.

All symbolic computations are over QQ; modular checks use integer arithmetic.
No floating point and no randomness are used.
"""
from itertools import combinations_with_replacement, permutations, product
from fractions import Fraction as F
from math import gcd
import json
import sympy as sp

# ---------- symmetric-coordinate conventions ----------
ALPHAS = list(combinations_with_replacement(range(4), 4))
PERMS = [tuple(sorted(set(permutations(a)))) for a in ALPHAS]
UNITS = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]

# ---------- the dense rank-one family used in the proof ----------
r1, r2, s1, s2 = sp.symbols("r1 r2 s1 s2")
US = sp.symbols("u0:3")
WS = sp.symbols("w0:3")
GENS = (r1, r2, s1, s2) + US + WS
V = (r1*s1, r1*s2, r2*s1, r2*s2)
ARGS = [(r2*US[i], -r1*US[i], r2*WS[i], -r1*WS[i])
        for i in range(3)] + [V]

# Each column is one symmetric-form coordinate; each row is one exact
# polynomial-coefficient equation.
polys = []
for perms in PERMS:
    total = 0
    for pm in perms:
        term = 1
        for slot, index in enumerate(pm):
            term *= ARGS[slot][index]
        total += term
    polys.append(sp.Poly(sp.expand(total), *GENS))
MONOMIALS = sorted(set(m for poly in polys for m in poly.monoms()))
M_FRAC = [[F(poly.coeff_monomial(m)) for poly in polys] for m in MONOMIALS]
assert all(x.denominator == 1 for row in M_FRAC for x in row)
M = [[int(x) for x in row] for row in M_FRAC]
assert len(M) == 80 and len(M[0]) == 35

# ---------- the two forms ----------
def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)

def trace(x):
    return x[0] + x[3]

def beta(x, y):
    # (det(x+y)-det(x)-det(y))/2, without constructing x+y.
    a, b, c, d = x
    e, f, g, h = y
    return F(a*h + d*e - b*g - c*f, 2)

def phi_det(args):
    x1, x2, x3, x4 = args
    return 2*(beta(x1, x2)*beta(x3, x4) +
              beta(x1, x3)*beta(x2, x4) +
              beta(x1, x4)*beta(x2, x3))

def psi_tr(args):
    total = F(0)
    for pm in permutations(range(4)):
        word = [args[i] for i in pm]
        value = word[0]
        for x in word[1:]:
            value = mul(value, x)
        total += trace(value)
    return total/F(24)

def coordinates(form):
    return [form([UNITS[i] for i in alpha]) for alpha in ALPHAS]

PHI = coordinates(phi_det)
PSI = coordinates(psi_tr)
assert PHI[0] == 0 and PSI[0] == 1  # independence in every allowed characteristic

def residual(form):
    return [sum((row[j]*form[j] for j in range(35)), F(0)) for row in M_FRAC]

assert all(x == 0 for x in residual(PHI))
assert all(x == 0 for x in residual(PSI))

# ---------- exact modular rank ----------
def rank_mod(rows, ncols, p):
    a = [[x % p for x in row] for row in rows if any(x % p for x in row)]
    rank = 0
    for c in range(ncols):
        pivot = next((i for i in range(rank, len(a)) if a[i][c]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][c], -1, p)
        a[rank] = [(x*inv) % p for x in a[rank]]
        for i in range(len(a)):
            if i != rank and a[i][c]:
                q = a[i][c]
                a[i] = [(x-q*y) % p for x, y in zip(a[i], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return rank

# ---------- three exact 33 by 33 minors ----------
ROWS = [
 [0,1,3,7,8,9,11,15,16,17,19,23,25,27,31,32,33,35,39,41,43,47,48,49,51,55,57,59,63,64,65,67,71],
 [0,1,3,7,8,9,11,15,16,17,19,23,25,27,31,32,33,35,39,41,43,47,48,49,51,55,57,59,63,64,67,71,75],
 [0,1,3,7,8,9,11,15,16,17,19,23,25,27,31,32,33,35,39,41,43,47,48,49,51,55,57,59,63,65,67,71,73],
]
COLS = [0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,24,25,26,27,28,29,30,31,32,33]

def det_int(matrix):
    """Bareiss determinant, with exact integer division."""
    a = [row[:] for row in matrix]
    n = len(a)
    sign = 1
    previous = 1
    for k in range(n-1):
        if a[k][k] == 0:
            pivot = next((i for i in range(k+1, n) if a[i][k]), None)
            if pivot is None:
                return 0
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        pivot_value = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                numerator = a[i][j]*pivot_value - a[i][k]*a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator//previous
        previous = pivot_value
        for i in range(k+1, n):
            a[i][k] = 0
    return sign*a[-1][-1]

DETS = [det_int([[M[i][j] for j in COLS] for i in rows]) for rows in ROWS]
assert DETS == [962280, 192456, -87480]
G = gcd(gcd(abs(DETS[0]), abs(DETS[1])), abs(DETS[2]))
assert G == 17496 == 2**3 * 3**7
assert DETS[0] == 55*G and DETS[1] == 11*G and DETS[2] == -5*G
assert DETS[1] % 5 != 0 and DETS[2] % 11 != 0 and DETS[0] % 7 != 0

MODULAR_RANKS = {p: rank_mod(M, 35, p) for p in (5, 7, 11, 13)}
assert all(rank == 33 for rank in MODULAR_RANKS.values())
for p in (5, 7, 11, 13):
    for form in (PHI, PSI):
        reduced = [(x.numerator * pow(x.denominator, -1, p)) % p for x in form]
        assert all(sum(row[j]*reduced[j] for j in range(35)) % p == 0
                   for row in M)

# ---------- diagonal identities and the obstruction relation ----------
I = (1, 0, 0, 1)
E11 = (1, 0, 0, 0)
E22 = (0, 0, 0, 1)
assert phi_det((I, I, I, I)) == 6
assert psi_tr((I, I, I, I)) == 2
assert phi_det((E11, E11, E11, E11)) == 0
assert phi_det((E22, E22, E22, E22)) == 0
assert psi_tr((E11, E11, E11, E11)) == 1
assert psi_tr((E22, E22, E22, E22)) == 1
assert mul(E11, E22) == (0, 0, 0, 0) and mul(E22, E11) == (0, 0, 0, 0)
assert phi_det((E11, E22, I, I)) == 2  # (9.6) does not imply orthosymmetry

# Exhaustive exact diagonal check over F_5 (625 matrices).
def mul_mod(x, y, p):
    return tuple(v % p for v in mul(x, y))

def power_mod(x, n, p):
    value = (1, 0, 0, 1)
    for _ in range(n):
        value = mul_mod(value, x, p)
    return value

for x in product(range(5), repeat=4):
    det = (x[0]*x[3] - x[1]*x[2]) % 5
    assert phi_det((x, x, x, x)) % 5 == 6*det*det % 5
    assert psi_tr((x, x, x, x)) % 5 == trace(power_mod(x, 4, 5)) % 5

# ---------- characteristic-3 sharpness: an explicit (9.6) counterexample ----------
def eval_symmetric(coefficients, args, p):
    total = 0
    for coefficient, perms in zip(coefficients, PERMS):
        for pm in perms:
            term = coefficient
            for slot, index in enumerate(pm):
                term *= args[slot][index]
            total += term
    return total % p

C3 = [1 if i in (0, 9, 21, 26, 34) else 0 for i in range(35)]
ELEMENTS3 = list(product(range(3), repeat=4))
ZERO3 = (0, 0, 0, 0)
CHECKED3 = 0
for v in ELEMENTS3:
    if v == ZERO3:
        continue
    annihilator = [x for x in ELEMENTS3 if mul_mod(x, v, 3) == ZERO3]
    for rest in product(annihilator, repeat=3):
        CHECKED3 += 1
        assert eval_symmetric(C3, tuple(rest)+(v,), 3) == 0
assert CHECKED3 == 23376
DIAG3 = [eval_symmetric(C3, (x, x, x, x), 3) for x in ELEMENTS3]
POWERS3 = [power_mod(x, 4, 3) for x in ELEMENTS3]
TAU3 = []
for tau in ELEMENTS3:
    if all(sum(tau[k]*POWERS3[j][k] for k in range(4)) % 3 == DIAG3[j]
           for j in range(len(ELEMENTS3))):
        TAU3.append(tau)
assert TAU3 == []
X3 = (0, 1, 1, 0)
Y3 = (0, 1, 1, 1)
assert power_mod(X3, 4, 3) == (1, 0, 0, 1)
assert power_mod(Y3, 4, 3) == (2, 0, 0, 2)
assert eval_symmetric(C3, (X3,)*4, 3) == 2
assert eval_symmetric(C3, (Y3,)*4, 3) == 0

# ---------- characteristic-2 orthosymmetry versus Jordan factorization ----------
ELEMENTS2 = list(product(range(2), repeat=4))
ZERO2 = (0, 0, 0, 0)
def phi2(x, y):
    return (x[0]*y[0] + x[3]*y[3]) % 2
ORTHOGONAL2 = 0
for x in ELEMENTS2:
    for y in ELEMENTS2:
        if mul_mod(x, y, 2) == ZERO2 and mul_mod(y, x, 2) == ZERO2:
            ORTHOGONAL2 += 1
            assert phi2(x, y) == 0
assert ORTHOGONAL2 == 40
for x in ELEMENTS2:
    assert phi2(x, x) == trace(power_mod(x, 2, 2)) % 2
assert phi2(E11, E11) == 1  # but E11 circle E11 = 2E11 = 0 in characteristic 2

print("ALL M2 CERTIFICATES PASSED")
print("constraint matrix: 80 x 35; both residuals zero over QQ")
print("minor determinants:", DETS)
print("gcd:", G, "= 2^3 * 3^7; determinants = 55g, 11g, -5g")
print("modular ranks:", MODULAR_RANKS)
print("diagonal identities: exhaustive over all 625 matrices in M2(F5)")
print("obstruction: P(I)=6a+2b, P(E11)=P(E22)=b; I^4=E11^4+E22^4 forces 6a=0")
print("char 3: (9.6) tuples checked:", CHECKED3, "; tau solutions:", TAU3)
print("char 3 relation: X^4+Y^4=0 but P(X)+P(Y)=2 for X=(0,1;1,0), Y=(0,1;1,1)")
print("char 2: orthosymmetric ordered pairs checked:", ORTHOGONAL2,
      "; diagonal equals tr(X^2), but phi2(E11,E11)=1 while E11 circle E11=0")

with open("m2_certificate_data.json", "w") as handle:
    json.dump({"alphas": ALPHAS, "generators": [str(x) for x in GENS],
               "monomials": [list(m) for m in MONOMIALS], "matrix": M,
               "phi_det": [str(x) for x in PHI], "psi_tr": [str(x) for x in PSI],
               "minor_rows": ROWS, "minor_cols": COLS, "determinants": DETS,
               "gcd": G, "modular_ranks": MODULAR_RANKS}, handle)
