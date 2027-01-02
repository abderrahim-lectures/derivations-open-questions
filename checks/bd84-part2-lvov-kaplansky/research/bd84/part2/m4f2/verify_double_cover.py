#!/usr/bin/env python3
"""Independent exact verification of the M_4(F_2) double-commutator cover."""
from pathlib import Path
import sys
from verify_m4f2 import direct_columns, matmul, trace

def comm(a,b): return matmul(a,b)^matmul(b,a)

def span(vectors):
    # Independent lowest-pivot basis and exhaustive exact span enumeration.
    basis={}
    for x in vectors:
        while x:
            p=(x&-x).bit_length()-1
            if p in basis: x^=basis[p]
            else: basis[p]=x; break
    values={0}
    for p in sorted(basis):
        values |= {x^basis[p] for x in tuple(values)}
    return values

def main():
    path=Path(sys.argv[1] if len(sys.argv)>1 else "double_commutator_cover_m4f2.txt")
    As=[]
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"): continue
        fields=line.split()
        As.append(int(fields[0],16))
    assert len(As)==244
    union=set()
    for a in As:
        direct=direct_columns(a,a,30)  # f(A,A,B), mask 30 = [[x,z],y]
        ad2=[comm(a,comm(a,1<<k)) for k in range(16)]
        assert direct==ad2, (hex(a),"polynomial/double-commutator mismatch")
        values=span(direct)
        assert all(trace(x)==0 for x in values)
        union |= values
    target={x for x in range(1<<16) if trace(x)==0}
    assert len(target)==32768
    assert union==target, (len(union),len(target),len(union-target),len(target-union))
    print(f"PASS: {len(As)} listed A matrices; direct f(A,A,B)=[A,[A,B]] for all 16 basis B")
    print(f"PASS: exact union has {len(union)} elements and equals sl_4(F_2)")
    print("DOUBLE_COMMUTATOR_COVER_PASS")

if __name__=="__main__": main()
