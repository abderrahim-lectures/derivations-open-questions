#!/usr/bin/env python3
"""Independent exact checker for M_4(F_2) single-pair rank witnesses.

Uses direct 4x4 matrix multiplication and direct evaluation of all six words;
does not use the C++ unit-product shortcuts.  Also computes the exact
S_3 x reversal orbit partition of the 31 nonzero forms with coefficient sum 0.
"""
from itertools import permutations
from pathlib import Path
import sys

WORDS = list(permutations(range(3)))  # lexicographic: 012,021,102,120,201,210
PIDX = {p:i for i,p in enumerate(WORDS)}
MASK_WORDS = [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
assert WORDS == MASK_WORDS

def coeffs(mask):
    return tuple((mask >> i) & 1 for i in range(6))

def encode(mask):
    return sum(c << i for i,c in enumerate(mask))

def mutate(c, tau):
    out = [0]*6
    for i,p in enumerate(WORDS):
        out[PIDX[tuple(tau[x] for x in p)]] = c[i]
    return tuple(out)

def reverse(c):
    out = [0]*6
    for i,p in enumerate(WORDS):
        out[PIDX[tuple(reversed(p))]] = c[i]
    return tuple(out)

def canon(mask):
    c = coeffs(mask)
    return min(encode(v) for tau in permutations(range(3))
               for v in (mutate(c,tau), reverse(mutate(c,tau))))

def matmul(a,b):
    """Direct row-major bit-matrix product over F_2."""
    out = 0
    for i in range(4):
        for j in range(4):
            bit = 0
            for k in range(4):
                bit ^= ((a >> (4*i+k)) & 1) & ((b >> (4*k+j)) & 1)
            out |= bit << (4*i+j)
    return out

def trace(a):
    return ((a>>0)^(a>>5)^(a>>10)^(a>>15)) & 1

def direct_columns(a,b,mask):
    """Direct f(a,b,E_k), with no optimized product identities."""
    c = coeffs(mask)
    cols = []
    for k in range(16):
        e = 1 << k
        values = (matmul(matmul(a,b),e),
                  matmul(matmul(a,e),b),
                  matmul(matmul(b,a),e),
                  matmul(matmul(b,e),a),
                  matmul(matmul(e,a),b),
                  matmul(matmul(e,b),a))
        v = 0
        for j in range(6):
            if c[j]: v ^= values[j]
        cols.append(v)
    return cols

def rank(vectors):
    """Independent lowest-pivot Gaussian elimination over F_2."""
    basis = {}
    for x in vectors:
        while x:
            p = (x & -x).bit_length()-1
            if p in basis: x ^= basis[p]
            else:
                basis[p] = x
                break
    return len(basis)

def invariants(mask):
    c = coeffs(mask)
    E = (c[0]+c[3]+c[4]) & 1
    O = (c[1]+c[2]+c[5]) & 1
    S = sum(c) & 1
    return E,O,S

def main():
    path = Path(sys.argv[1] if len(sys.argv)>1 else "rank_witnesses_m4f2.txt")
    witnesses = {}
    for line in path.read_text().splitlines():
        if not line or line.startswith("#") or line.startswith("UNRESOLVED"): continue
        fields = line.split()
        if len(fields) != 17: raise AssertionError((line,len(fields)))
        vals = [int(x,16) if i>=15 else int(x) for i,x in enumerate(fields)]
        mask = vals[0]
        c = tuple(vals[1:7]); E,O,S,target,a,b,r = vals[7:14]
        assert c == coeffs(mask)
        assert (E,O,S) == invariants(mask)
        assert target == (15 if E==O==0 else 16)
        assert a == vals[15] and b == vals[16]
        cols = direct_columns(a,b,mask)
        actual = rank(cols)
        assert actual == r == target, (mask,actual,r,target)
        if target == 15:
            assert all(trace(x)==0 for x in cols)
        witnesses[mask] = (a,b,actual)
        print(f"PASS mask={mask:02d} rank={actual} a={a:04x} b={b:04x}")

    classes = {}
    for mask in range(1,64):
        if invariants(mask)[2] == 0:
            classes.setdefault(canon(mask),[]).append(mask)
    assert sum(map(len,classes.values())) == 31
    assert len(classes) == 7
    covered = set()
    print("ORBITS")
    for rep,members in sorted(classes.items()):
        direct = sorted(set(members) & set(witnesses))
        if direct: covered.update(members)
        print(f"rep={rep:02d} size={len(members)} direct={direct} members={members}")
    elementary = {m for m in range(1,64) if invariants(m)[2] == 1}
    assert len(elementary) == 32
    print(f"verified direct witnesses={len(witnesses)}; orbit-covered S=0 forms={len(covered)}")
    print(f"elementary S!=0 forms={len(elementary)}; unresolved S=0 forms={sorted(set(range(1,64))-elementary-covered-{0})}")
    remaining_reps = sorted(set(classes)-{canon(m) for m in covered})
    assert remaining_reps == [6, 10, 30, 63], remaining_reps
    print(f"UNRESOLVED_REPS={remaining_reps} (handled structurally: 6, 10, 30, 63)")

if __name__ == "__main__": main()
