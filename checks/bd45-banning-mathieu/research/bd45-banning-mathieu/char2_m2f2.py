#!/usr/bin/env python3
"""
Exact characteristic-2 counterexample for BD-45.

A = M_2(F_2) is a prime ring (hence semiprime), and its extended centroid is
C = Z(A) = F_2.  The map

    q([[a,b],[c,d]]) = [[0, b(a+b+d)], [c(a+c+d), 0]]

is the trace of an F_2-bilinear (biadditive) map B : A x A -> A and is
commuting: [q(X), X] = 0 for every X in M_2(F_2).

It is NOT of the standard form q(X) = lambda X^2 + mu(X) X + nu(X) I with
lambda in F_2, mu : A -> F_2 additive and nu : A -> F_2 a quadratic map
(trace of a biadditive map into F_2).

This script verifies everything exactly by finite enumeration.
"""
import itertools

p = 2
# Elements of M_2(F_2): tuple (a,b,c,d) = [[a,b],[c,d]]
def mat_mul(X, Y):
    a,b,c,d = X; e,f,g,h = Y
    return ((a*e+b*g)%2, (a*f+b*h)%2, (c*e+d*g)%2, (c*f+d*h)%2)

def mat_add(X, Y):
    return tuple((X[i]+Y[i])%2 for i in range(4))

def q(X):
    a,b,c,d = X
    y = (b*(a+b+d)) % 2
    z = (c*(a+c+d)) % 2
    return (0, y, z, 0)

def ext_centroid_basis():
    # Z(M_2(F_2)) = F_2 I; the standard-form definition uses lambda in F_2
    return [1]

# --- Biadditive map B with B(X,X)=q(X) ---
# basis e0=E11, e1=E12, e2=E21, e3=E22
basis = [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
# Define B on ordered basis pairs.  For i<j we put the polar cross coefficient
# on (e_i,e_j) and zero on (e_j,e_i); diagonal entries B(e_i,e_i)=q(e_i).
Btab = {}
for i in range(4):
    Btab[(i,i)] = q(basis[i])
for i in range(4):
    for j in range(i+1,4):
        cross = mat_add(mat_add(q(mat_add(basis[i],basis[j])), q(basis[i])), q(basis[j]))
        Btab[(i,j)] = cross
        Btab[(j,i)] = (0,0,0,0)

def B(X, Y):
    res = (0,0,0,0)
    for i in range(4):
        for j in range(4):
            if X[i] and Y[j]:
                res = mat_add(res, Btab[(i,j)])
    return res

all_mats = list(itertools.product([0,1], repeat=4))

# 1. q is a trace of the biadditive map B
for X in all_mats:
    assert B(X, X) == q(X), (X, B(X,X), q(X))
    # check bilinearity on all pairs as well
for i in range(4):
    ei = basis[i]
    for X in all_mats:
        for Y in all_mats:
            assert B(mat_add(X,Y), ei) == mat_add(B(X,ei), B(Y,ei))
            assert B(ei, mat_add(X,Y)) == mat_add(B(ei,X), B(ei,Y))

# 2. q is commuting
for X in all_mats:
    assert mat_mul(q(X), X) == mat_mul(X, q(X)), X

# 3. q is not of standard form.
# Enumerate lambda in F_2, additive mu (all 16 F_2-linear maps A->F_2),
# and quadratic nu into F_2 (all 1024 choices: values on the 4 basis vectors
# and the 6 unordered pairs of distinct basis vectors determine a quadratic map).
# Any trace of a biadditive map into F_2 is determined by these 10 numbers:
# nu(sum x_i e_i) = sum_i x_i nu(e_i) + sum_{i<j} x_i x_j P_{ij}
# where P_{ij} = B_nu(e_i,e_j)+B_nu(e_j,e_i) is the polar value.
def quad_eval(vals10, X):
    diag = vals10[:4]
    cross = vals10[4:]
    res = 0
    for i in range(4):
        if X[i]:
            res ^= diag[i]
    pos = 0
    for i in range(4):
        for j in range(i+1,4):
            if X[i] and X[j]:
                res ^= cross[pos]
            pos += 1
    return res

solutions = []
for lam in range(2):
    for mu_bits in range(16):
        # mu(a,b,c,d) = m0*a+m1*b+m2*c+m3*d
        mu = [(mu_bits >> i) & 1 for i in range(4)]
        for vals in itertools.product([0,1], repeat=10):
            ok = True
            for X in all_mats:
                # lambda X^2 + mu(X) X + nu(X) I
                X2 = mat_mul(X, X)
                muX = sum(mu[i]*X[i] for i in range(4)) % 2
                nuX = quad_eval(vals, X)
                rhs = tuple((lam*X2[i] + muX*X[i] + nuX*(1 if i in (0,3) else 0)) % 2 for i in range(4))
                if rhs != q(X):
                    ok = False
                    break
            if ok:
                solutions.append((lam, tuple(mu), vals))
assert len(solutions) == 0, solutions[:1]
print("CHAR2_COUNTEREXAMPLE_VERIFIED")
print("q(a,b,c,d) = (0, b(a+b+d), c(a+c+d), 0) on M_2(F_2)")
print("checked all 16 matrices for commuting and trace; all 32768 standard-form parameters fail")
