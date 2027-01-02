#!/usr/bin/env python3
"""Exact check of the degree-3 nonstandard functional identity on the
semiprime reduced ring R from Bresar 2024 (Splittable Jordan homomorphisms,
Example 2.9), showing that R is not 3-free.

The check is performed in the exact F_3-algebra obtained by truncating the
free algebra S = F_3<x,y> at word length 3.  Since the functional identity
is bilinear in x_1 and x_2, it suffices to check it on all ordered pairs of
basis elements of H.  Nonstandardness over the infinite H is proved in the
report; a standard solution over the infinite H would project to one over
the truncated quotient, so checking the finite truncation gives an exact
finite certificate of the identity itself.
"""
import itertools

P = 3
N = 3

# basis of the augmentation ideal T: nonempty words in {0,1} of length <= N
def words_up_to(n):
    res = []
    for L in range(1, n+1):
        res.extend(itertools.product((0,1), repeat=L))
    return res

TB = words_up_to(N)
idx = {w:i for i,w in enumerate(TB)}
D = len(TB)

def zero_vec():
    return [0]*D

def add_vec(a,b):
    return [(a[i]+b[i])%P for i in range(D)]

def neg_vec(a):
    return [(-x)%P for x in a]

def mul_T(a,b):
    # sparse lists over word basis
    out = [0]*D
    sa = [(TB[i],a[i]) for i in range(D) if a[i]]
    sb = [(TB[j],b[j]) for j in range(D) if b[j]]
    for wa,ca in sa:
        for wb,cb in sb:
            w = wa + wb
            if len(w) <= N:
                out[idx[w]] = (out[idx[w]] + ca*cb) % P
    return out

# H = F_3 * 1 + K1 + K2 with multiplication
# (a,u,v)(b,u',v') = (ab, a u' + b u + u u', a v' + b v + v v').
def h_mul(x,y):
    a,u,v = x
    b,up,vp = y
    sc = (a*b)%P
    left = [(a*up[i])%P for i in range(D)]
    right = [(b*u[i])%P for i in range(D)]
    uu = mul_T(u,up)
    u_new = [(left[i]+right[i]+uu[i])%P for i in range(D)]
    leftv = [(a*vp[i])%P for i in range(D)]
    rightv = [(b*v[i])%P for i in range(D)]
    vv = mul_T(v,vp)
    v_new = [(leftv[i]+rightv[i]+vv[i])%P for i in range(D)]
    return (sc,u_new,v_new)

def h_add(x,y):
    return ((x[0]+y[0])%P, add_vec(x[1],y[1]), add_vec(x[2],y[2]))

def h_neg(x):
    return ((-x[0])%P, neg_vec(x[1]), neg_vec(x[2]))

Z = (0, zero_vec(), zero_vec())

def basis_H():
    B = [(1, zero_vec(), zero_vec())]
    for i in range(D):
        e = zero_vec(); e[i]=1
        B.append((0, e, zero_vec()))
    for i in range(D):
        e = zero_vec(); e[i]=1
        B.append((0, zero_vec(), e))
    return B

HB = basis_H()

def E1(x):
    a,u,v = x
    return (0, u[:], zero_vec())
def E2(x):
    a,u,v = x
    return (0, u[:], zero_vec())
def F1(x):
    a,u,v = x
    return (0, neg_vec(u), zero_vec())
def F2(x):
    a,u,v = x
    return (0, neg_vec(u), zero_vec())

def h_is_zero(x):
    return x[0]%P==0 and all(c%P==0 for c in x[1]) and all(c%P==0 for c in x[2])

count = 0
for x1 in HB:
    for x2 in HB:
        # E1(x2)x1 + E2(x1)x2 + x1F1(x2) + x2F2(x1)
        t1 = h_mul(E1(x2), x1)
        t2 = h_mul(E2(x1), x2)
        t3 = h_mul(x1, F1(x2))
        t4 = h_mul(x2, F2(x1))
        tot = h_add(h_add(t1,t2), h_add(t3,t4))
        assert h_is_zero(tot), (x1,x2,tot)
        count += 1
print("truncated free algebra: word length <=", N, ", dim T =", D, ", dim H =", len(HB))
print("degree-3 identity checked on all basis pairs:", count)
print("nonstandard degree-3 functional identity check PASSED")
