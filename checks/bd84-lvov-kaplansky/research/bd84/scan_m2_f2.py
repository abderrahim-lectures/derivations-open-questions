#!/usr/bin/env python3
"""Exact scan: multilinear polynomials on M_2(F_2), degrees 2,3.
Word basis indexed by permutations of (0,...,m-1) in one-line form.
Matrix encoded as 4-bit int: bit (2*i+j) = entry i,j (i,j in {0,1}).
Multiplication over F_2 exact via lookup table.
"""
from itertools import permutations, product
import json, sys

def mat_from_bits(x):
    return [[(x >> (2*i+j)) & 1 for j in range(2)] for i in range(2)]
def bits_from_mat(M):
    return sum((M[i][j] & 1) << (2*i+j) for i in range(2) for j in range(2))
def mul(A, B):
    Am, Bm = mat_from_bits(A), mat_from_bits(B)
    C = [[0,0],[0,0]]
    for i in range(2):
        for j in range(2):
            s = 0
            for k in range(2): s ^= Am[i][k] & Bm[k][j]
            C[i][j] = s
    return bits_from_mat(C)

MUL = [[mul(a,b) for b in range(16)] for a in range(16)]
N = 16
ADD = [[a^b for b in range(N)] for a in range(N)]
PERMS = list(permutations(range(3)))  # 6 words

def image_deg3(mask, tuples):
    im = 0
    # mask bit over PERMS order
    words = [tuple(PERMS[k]) for k in range(6) if (mask>>k)&1]
    for (a,b,c) in tuples:
        arr = (a,b,c)
        val = 0
        for w in words:
            t = MUL[arr[w[0]]][arr[w[1]]]
            t = MUL[t][arr[w[2]]]
            val ^= t
        im |= 1 << val
    return im

def closure_ok_bits(im):
    # image as 16-bit mask; check closed under XOR
    elems = [x for x in range(16) if (im>>x)&1]
    for u in elems:
        for v in elems:
            if not ((im >> (u^v)) & 1):
                return False, (u,v,u^v)
    return True, None

# degree 2 first: 2 words x1x2 (bits12) and x2x1 (bits21); represent coeff (alpha,beta) in F2
# words in PERMS2
P2 = [(0,1),(1,0)]
def image_deg2(mask, tuples):
    im = 0
    words = [P2[k] for k in range(2) if (mask>>k)&1]
    for (a,b) in tuples:
        arr=(a,b); val=0
        for w in words:
            val ^= MUL[arr[w[0]]][arr[w[1]]]
        im |= 1 << val
    return im

tups2 = list(product(range(16), repeat=2))
tups3 = list(product(range(16), repeat=3))
print("M_2(F_2), degree 2:")
for mask in range(4):
    im = image_deg2(mask, tups2)
    ok, bad = closure_ok_bits(im)
    print(f"  poly mask {mask:02b} image_size {bin(im).count('1')} closed {ok} bad {bad}")

print("M_2(F_2), degree 3: 64 polys, 4096 tuples")
res = {}
fails = []
for mask in range(64):
    im = image_deg3(mask, tups3)
    ok, bad = closure_ok_bits(im)
    sz = bin(im).count('1')
    res[mask] = (sz, ok, bad)
    if not ok:
        fails.append((mask, im, bad))
    # also check image invariant under reversal: rev maps permutation (p0,p1,p2)->(p2,p1,p0)
print("  closure failures:", len(fails))
for mask, im, bad in fails[:20]:
    words = [PERMS[k] for k in range(6) if (mask>>k)&1]
    print("   FAIL mask", mask, "words", words, "im_size", bin(im).count('1'), "bad pair", bad)
from collections import Counter
cnt = Counter((v[0], v[1]) for v in res.values())
print("  image size,closed counts:", sorted(cnt.items()))
# distribution by size
print("  size distribution:", sorted(Counter(v[0] for v in res.values()).items()))
json.dump({str(k): {"image_size": v[0], "closed": v[1], "bad": v[2],
                    "words": [PERMS[k2] for k2 in range(6) if (k>>k2)&1]}
           for k,v in res.items()}, open('results/bd84-m2-f2-deg3.json','w'), indent=0)
print("wrote results/bd84-m2-f2-deg3.json")
