#!/usr/bin/env python3
"""Classify all 64 degree-3 coefficient masks on M_4(F_2).

Computational inputs are independently checked elsewhere:
  verify_m4f2.py          direct rank and orbit checks
  verify_double_cover.py  exact sl_4 union for the proper orbit
  verify_symbolic.py      normal-form and s_3 block identities
The structural proof tags are proved in report.md.
"""
from pathlib import Path
import sys
from verify_m4f2 import coeffs, invariants, canon, direct_columns, rank

EXPECTED = {
    3:[3,5,12,18,40,48],
    6:[6,9,17,24,34,36],
    10:[10,20,33],
    15:[15,23,45,51,58,60],
    27:[27,29,39,46,54,57],
    30:[30,43,53],
    63:[63],
}
PROOF = {
    3:("M4","rank16_orbit",5),
    6:("sl4","unit_specialization_commutator",None),
    10:("M4","rank_normal_form_commutator",33),
    15:("sl4","rank15_orbit",15),
    27:("M4","rank16_orbit",27),
    30:("sl4","double_commutator_cover",30),
    63:("M4","standard_s3_block_construction",63),
}
SELECTED_WITNESSES = {
    5:(0x0021,0x2184,16),
    27:(0x0021,0x2184,16),
    15:(0x0421,0xc218,15),
}

def main():
    classes={}
    for mask in range(1,64):
        if invariants(mask)[2]==0:
            classes.setdefault(canon(mask),[]).append(mask)
    assert classes==EXPECTED, classes
    for mask,(a,b,target) in SELECTED_WITNESSES.items():
        columns=direct_columns(a,b,mask)
        assert rank(columns)==target
        print(f"PASS selected rank certificate mask={mask:02d} rank={target} a={a:04x} b={b:04x}")

    rows=[]
    counts={"0":0,"sl4":0,"M4":0}
    for mask in range(64):
        c=coeffs(mask)
        if mask==0:
            image,proof,rep="0","zero_polynomial",0
        else:
            E,O,S=invariants(mask)
            if S:
                image,proof,rep="M4","f(x,I,I)=x",0
            else:
                rep=canon(mask)
                image,proof,witness=PROOF[rep]
                proof=f"{proof} (orbit rep {rep:02d})"
        counts[image]+=1
        E,O,S=invariants(mask)
        rows.append(f"{mask:02d} {''.join(map(str,c))} E={E} O={O} S={S} image={image} proof={proof}")
    assert counts=={"0":1,"sl4":15,"M4":48},counts
    for mask in range(1,64):
        E,O,S=invariants(mask)
        expected="sl4" if E==O==0 else "M4"
        row=rows[mask]
        assert f"image={expected} " in row,(mask,row,expected)
    out=Path(sys.argv[1] if len(sys.argv)>1 else "classification_m4f2.txt")
    out.write_text("# mask c012021102120201210 E O S image proof\n"+"\n".join(rows)+"\n")
    print("COUNTS: zero=1 sl4=15 M4=48; total=64")
    print("CLASSIFICATION_M4F2_PASS")

if __name__=="__main__": main()
