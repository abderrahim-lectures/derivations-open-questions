#!/usr/bin/env python3
"""Deterministic verification of all BD-84 exact output files."""
import json, re, sys, os
ok=True
def check(cond,msg):
    global ok
    print(("PASS " if cond else "FAIL ")+msg)
    if not cond: ok=False

# 1. M_2(F_2) degree 2,3 tuple scan JSON
j=json.load(open('results/bd84-m2-f2-deg3.json'))
from collections import Counter
cnt=Counter(v['image_size'] for v in j.values())
check(len(j)==64 and cnt==Counter({1:1,8:15,16:48}), f"M_2(F_2) deg3 JSON: 64 polys, sizes {dict(cnt)}")
check(all(v['closed'] for v in j.values()), "M_2(F_2) deg3 JSON: all closed")

# 2. output files text checks
def txt(fn): return open(fn).read() if os.path.exists(fn) else ''
s=txt('results/bd84-m2-f2-deg3-output.txt')
check('closure failures: 0' in s, "M_2(F_2) deg3 output exists")
# scan_m2_f2.py prints degree 2 and 3 summaries
check('M_2(F_2), degree 3: 64 polys, 4096 tuples' in s and 'closure failures: 0' in s, "M_2(F_2) deg3 standard scan: 0 failures")

s=txt('results/bd84-m2-f2-deg3-pairs.txt')
check('closure failures: 0' in s and 'size 8 : 15 polys' in s and 'size 16 : 48 polys' in s, "M_2(F_2) deg3 pair-map cross-check")

s=txt('results/bd84-m2-f3-deg3-output.txt')
check('closure failures: 0' in s and 'size 27 : 80 polys' in s and 'size 81 : 648 polys' in s, "M_2(F_3) deg3 all 728 polys: sizes 27/81, 0 failures")

s=txt('results/bd84-m2-f2-deg3-orbit-output.txt')
check('closure_failures=0' in s and 'size 8 closed 1: 3' in s and 'size 16 closed 1: 9' in s and 'sl2=3 full=9' in s, "M_2(F_2) deg3 orbit scan: sizes 8/16, 0 failures")
s=txt('results/bd84-m2-f3-deg3-orbit-output.txt')
check('closure_failures=0' in s and 'size 27 closed 1: 9' in s and 'size 81 closed 1: 42' in s and 'sl2=9 full=42' in s, "M_2(F_3) deg3 orbit scan: sizes 27/81, 0 failures")
s=txt('results/bd84-m2-f4-deg3-output.txt')
check('closure_failures=0' in s and 'size 64 closed 1: 12' in s and 'size 256 closed 1: 133' in s and 'sl2=12 full=133' in s, "M_2(F_4) deg3 145 orbits: sizes 64/256, 0 failures")

s=txt('results/bd84-m2-f5-deg3-output.txt')
check('closure_failures=0' in s and 'size 125 closed 1: 20' in s and 'size 625 closed 1: 368' in s and 'sl2=20 full=368' in s, "M_2(F_5) deg3 388 orbits: sizes 125/625, 0 failures")

s=txt('results/bd84-m3-f2-deg3-output.txt')
check('closure failures: 0' in s and 'size 256 : 15 polys' in s and 'size 512 : 48 polys' in s, "M_3(F_2) deg3 63 polys: sizes 256/512, 0 failures")
lines=[l.split() for l in s.splitlines() if l.startswith('mask ')]
W=[l for l in lines if l[2]=='W=1']; nonW=[l for l in lines if l[2]=='W=0']
check(len(lines)==63 and len(W)==15 and all(l[4]=='256' for l in W) and all(l[4]=='512' for l in nonW), "M_3(F_2) deg3: W masks exactly the 15 size-256 polys; non-W all 512")
check(s.count('trZeroEquality=1')==15, "M_3(F_2) deg3: all 15 W images equal trace-zero sl_3")

s=txt('results/bd84-m2-f2-deg4-output.txt')
check('orbits under S_4 x reversal (order 48): 355047' in s and 'closure failures among orbit reps: 0' in s, "M_2(F_2) deg4: 355047 orbits, 0 failures")
check('size 1 : 1 polys' in s and 'size 2 : 14 polys' in s and 'size 8 : 262128 polys' in s and 'size 16 : 16515072 polys' in s and 'total nonzero polys: 16777215' in s, "M_2(F_2) deg4 weighted distribution matches")
check('NONCENTRAL' not in s and 'NONSL' not in s, "M_2(F_2) deg4: all size-2 images {0,I}, all size-8 images sl_2")

s=txt('results/bd84-degree2-scans-output.txt')
check('M_2(F_2) degree 2: |A|=16, trace-zero=8' in s and 'M_2(F_3) degree 2: |A|=81, trace-zero=27' in s and 'M_3(F_2) degree 2: |A|=512, trace-zero=256' in s and 'closed=True' in s and 'closed=False' not in s, "degree-2 scans on M_2(F_2), M_2(F_3), M_3(F_2) all closed")

# M_3(F_3) degree 3 certificate from m5 plus independent C++ verification
cert=json.load(open('results/bd84-m5-m3f3-certificate.json'))
orb=cert['orbits']
check(len(orb)==51 and sum(len(o['pairs']) for o in orb)==1781, f"M_3(F_3) deg3 certificate: 51 orbits, 1781 listed pairs")
check(sum(1 for o in orb if o['trace_zero'])==9 and sum(1 for o in orb if not o['trace_zero'])==42, "M_3(F_3) deg3 certificate: 9 trace-zero / 42 non-trace-zero orbits")
# certificate representatives must equal our normalized orbit reps for q=3
mine=set()
for l in open('.scratch/bd84_reps_q3.txt'):
    if l.startswith('#'): continue
    v=tuple(int(x) for x in l.split()[:6])
    first=next(x for x in v if x)
    if first==2: v=tuple((2*x)%3 for x in v)
    mine.add(v)
certreps=set()
for o in orb:
    v=tuple(o['form']); first=next(x for x in v if x)
    if first==2: v=tuple((2*x)%3 for x in v)
    certreps.add(v)
check(certreps==mine, "M_3(F_3) deg3 certificate reps equal our 51 normalized orbit reps")
s=txt('results/bd84-m5-m3f3-verification.txt')
check('BD84_M5_M3F3_PASS' in s and 'TOTAL listed-orbit pairs processed: 1781' in s, "M_3(F_3) deg3 m5 pure-Python verifier passes")
s=txt('results/bd84-m5-m3f3-cpp-verification.txt')
check('BD84_CPP_M5_CERT_OK' in s and 'failures=0' in s, "M_3(F_3) deg3 independent C++ verifier passes (fill=19683 or trace-zero=6561)")

# supplementary M_2(F_7) degree 3 member output (structural verification; not regenerated here)
s=txt('results/bd84-m2-f7-deg3-output.txt')
ls7=[l.split() for l in s.splitlines() if l.startswith('rep ')]
from collections import Counter as _C
sz7=_C(int(l[8].split('=')[1]) for l in ls7)
check(len(ls7)==1779 and sz7==_C({2401:1733,343:46}) and 'closed=false' not in s and 'closure failures among orbit reps: 0' in s, "M_2(F_7) deg3 supplementary: 1779 orbits, sizes 343(46)/2401(1733), 0 failures")
def _inW7(l):
    c=list(map(int,l[2:8])); return (c[0]+c[3]+c[4])%7==0 and (c[1]+c[2]+c[5])%7==0
check(all(_inW7(l)==(int(l[8].split('=')[1])==343) for l in ls7), "M_2(F_7) deg3: size-343 orbits exactly the W-orbits")

# orbit rep counts
for q,exp in [(2,12),(3,51),(4,145),(5,388),(7,1779)]:
    fn=f'.scratch/bd84_reps_q{q}.txt'
    if os.path.exists(fn):
        n=sum(1 for l in open(fn) if l.strip() and not l.startswith('#'))
        check(n==exp, f"orbit reps q={q}: {n} == {exp}")
        if q==7:
            nw=sum(1 for l in open(fn) if l.strip() and not l.startswith('#') and l.split()[6]=='1')
            check(nw==46, f"orbit reps q=7: W reps {nw} == 46")
print("ALL BD84 OUTPUT CHECKS PASSED" if ok else "BD84 OUTPUT CHECKS FAILED")
sys.exit(0 if ok else 1)
