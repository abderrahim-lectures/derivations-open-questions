#!/usr/bin/env python3
"""Exact symbolic checks of the cubic normal forms used in report.md.

All polynomial arithmetic is over F_2. The s_3 block computation treats
P,E,C,G,F as noncommutative block atoms, b as a central scalar, and I as 1.
"""
from itertools import permutations

WORDS = list(permutations(range(3)))

def C(*terms):
    out = {}
    for b,w in terms:
        key = (b,tuple(w))
        out[key] = out.get(key,0)^1
    return {k:v for k,v in out.items() if v}

ZERO = {}
ONE = C((0,()))
def atom(name,b=0): return C((b,() if not name else (name,)))
def add(p,q):
    out = dict(p)
    for k,v in q.items():
        out[k] = out.get(k,0)^v
        if not out[k]: del out[k]
    return out
def mul(p,q):
    out = {}
    for (b,w),v in p.items():
        for (c,u),d in q.items():
            if v&d:
                key = (b+c,w+u)
                out[key] = out.get(key,0)^1
                if not out[key]: del out[key]
    return out
def mm(a,b):
    return [[add(mul(a[i][0],b[0][j]),mul(a[i][1],b[1][j]))
             for j in range(2)] for i in range(2)]

def word_index(word): return WORDS.index(tuple(word))

def check_normal_forms():
    # [[x,z],y] = xzy + zxy + yxz + yzx.
    terms = [(0,2,1),(2,0,1),(1,0,2),(1,2,0)]
    mask = sum(1<<word_index(w) for w in terms)
    assert mask == 30
    # mask 6 = xzy + yxz; at x=1 this is zy + yz.
    mask6 = (1<<word_index((0,2,1))) | (1<<word_index((1,0,2)))
    assert mask6 == 6
    specialized = [tuple(i for i in w if i != 0)
                   for w in ((0,2,1),(1,0,2))]
    assert specialized == [(2,1),(1,2)]
    print("PASS: mask 30 = [[x,z],y]; mask 6 at x=I is zy+yz=[z,y]")

def check_s3_blocks():
    P,E,Cc,G,F = (atom(x) for x in ("P","E","C","G","F"))
    b = atom("",1)  # central b: b-power one, empty noncommutative word
    X = [[P,ZERO],[Cc,b]]
    Y = [[ONE,ZERO],[ZERO,ZERO]]
    Z = [[E,F],[G,ZERO]]
    inputs = (X,Y,Z)
    total = [[ZERO,ZERO],[ZERO,ZERO]]
    for word in WORDS:
        product = [[ONE,ZERO],[ZERO,ONE]]
        for i in word: product = mm(product,inputs[i])
        for i in range(2):
            for j in range(2):
                total[i][j] = add(total[i][j],product[i][j])
    expected = [[add(mul(E,P),mul(P,E)),mul(b,F)],
                [mul(b,G),mul(Cc,F)]]
    assert total == expected
    print("PASS: exact six-word s_3 expansion gives [[ [E,P],bF],[bG,CF]]")

if __name__ == "__main__":
    check_normal_forms()
    check_s3_blocks()
    print("SYMBOLIC_CUBIC_CHECKS_PASS")
