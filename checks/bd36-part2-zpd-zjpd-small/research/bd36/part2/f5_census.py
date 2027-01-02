#!/usr/bin/env python3
"""Exact F_5 dimension-3 census from Bekbaev--Rakhimov (arXiv:2508.04104v7, char!=2,3)."""
import os, sys, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'research', 'bd36'))
from zpd_core import Algebra, rank_mat
DEC = os.path.join(ROOT, '.scratch', 'bd36', 'part2', 'decide')

# Matrices of structure constants from arXiv:2508.04104v7 Section 3, Theorem 2.
# row k, columns (i,j) in order (0,0),(0,1),(0,2),(1,0),(1,1),(1,2),(2,0),(2,1),(2,2).
M = {
 1: [['1','0','0','0','0','0','0','0','0'],['0','1','0','1','0','0','0','1','0'],['0','0','1','0','0','0','1','0','1']],
 2: [['1','0','0','0','1','-1','1','0','0'],['0','1','0','1','0','1','0','1','0'],['0','0','1','0','0','1','0','0','1']],
 3: [['1','0','1','0','1','0','0','-1','0'],['0','1','0','1','0','1','0','1','0'],['0','0','0','0','0','0','1','1','1']],
 4: [['1','0','0','0','0','0','0','0','0'],['0','1','0','0','0','0','0','0','0'],['0','0','1','0','0','0','0','0','0']],
 5: [['1','0','0','0','0','0','0','0','0'],['0','0','0','1','0','0','0','0','0'],['0','0','0','0','0','0','1','0','0']],
 6: [['1','0','0','0','0','0','0','0','0'],['0','0','0','0','0','0','0','0','0'],['0','0','1','0','0','0','0','0','0']],
 7: [['1','0','0','0','0','0','0','0','0'],['0','0','0','0','0','0','0','0','0'],['0','0','0','0','0','0','1','0','0']],
 8: [['1','0','0','0','0','0','0','0','0'],['0','1','0','1','0','0','0','0','0'],['0','0','1','0','0','0','0','0','0']],
 9: [['1','0','0','0','0','0','0','0','0'],['0','1','0','1','0','0','0','0','0'],['0','0','0','0','0','0','1','0','0']],
 10:[['1','0','0','0','t','0','0','0','0'],['0','1','0','1','0','0','0','0','0'],['0','0','0','0','0','0','0','0','0']],
 11:[['1','0','0','0','t','0','0','0','0'],['0','1','0','1','0','0','0','0','0'],['0','0','0','0','0','0','0','0','1']],
 12:[['1','0','0','0','0','0','0','0','0'],['0','1','0','1','0','0','0','0','1'],['0','0','1','0','0','0','1','0','0']],
 13:[['1','0','0','0','0','0','0','0','0'],['0','1','0','1','0','0','0','0','0'],['0','0','1','0','0','0','1','0','0']],
 14:[['1','0','0','0','1','0','0','0','t'],['0','1','0','1','0','0','0','0','t'],['0','0','1','0','0','1','1','1','1']],
 15:[['1','0','0','0','0','0','0','0','0'],['0','0','0','0','0','0','0','0','0'],['0','0','0','0','0','0','0','0','0']],
 16:[['1','0','0','0','0','0','0','0','0'],['0','1','0','0','0','0','0','0','0'],['0','0','0','0','0','0','1','0','0']],
 17:[['0','0','0','0','0','0','0','0','0'],['1','0','0','0','0','0','0','0','0'],['0','0','0','0','0','0','0','0','1']],
 19:[['0','0','0','0','0','1','0','1','0'],['0','0','0','0','0','0','0','0','0'],['0','0','0','0','0','0','0','0','0']],
 20:[['0','0','0','0','0','-1','0','1','0'],['0','0','0','0','0','0','0','0','0'],['0','0','0','0','0','0','0','0','0']],
 21:[['0','0','0','0','0','1','0','1','0'],['0','0','0','0','0','0','0','0','1'],['0','0','0','0','0','0','0','0','0']],
 22:[['0','0','0','0','0','0','0','0','0'],['1','0','0','0','0','0','0','0','t'],['0','0','0','0','0','0','0','0','0']],
 23:[['0','0','0','0','0','0','0','0','0'],['1','0','0','0','0','0','1','0','t'],['0','0','0','0','0','0','0','0','0']],
}

def make_alg(lab, t=0):
 mat = M[lab]; p=5
 mult=[[[0]*3 for _ in range(3)] for _ in range(3)]
 for k in range(3):
  for idx in range(9):
   i,j=divmod(idx,3)
   expr=mat[k][idx].replace('t',str(t))
   mult[i][j][k]=int(expr)%p
 return Algebra(p,mult,f'As{lab}({t})')

def decide_c(A, jordan):
 n=A.n;p=A.p; parts=[]
 for i in range(n):
  for j in range(n): parts.append(' '.join(str(A.mult[i][j][k]) for k in range(n)))
 inp=f"{p} {n} {1 if jordan else 0}\n"+' '.join(parts)+'\n'
 o=list(map(int,subprocess.check_output([DEC],input=inp.encode()).decode().split()))
 return dict(rank=o[3],dim_ker=o[4],dim_U=o[5],ok=bool(o[6]),gap=o[4]-o[5])

def assoc(A):
 m=A.mult;p=A.p
 for i in range(3):
  for j in range(3):
   for k in range(3):
    ab=m[i][j]; bc=m[j][k]
    L=[sum(ab[q]*m[q][k][t] for q in range(3))%p for t in range(3)]
    R=[sum(bc[q]*m[i][q][t] for q in range(3))%p for t in range(3)]
    if L!=R:return False
 return True

def check_iso_as22_1_to_as19():
 # T(f0)=e1+3e2, T(f1)=e0, T(f2)=2e1+4e2 from As22(1) to As19.
 A=make_alg(22,1); B=make_alg(19,0); p=5
 cols=[(0,1,3),(1,0,0),(0,2,4)]
 # matrix M[i][a]=cols[a][i]
 colv=[[cols[a][i]%p for i in range(3)] for a in range(3)]
 # multiply vectors in A and check T(x*y)=T(x)*T(y) on basis pairs
 def toB(v): return [sum(v[a]*colv[a][i] for a in range(3))%p for i in range(3)]
 def mv(Alg,x,y): return [sum(x[i]*y[j]*Alg.mult[i][j][k] for i in range(3) for j in range(3))%p for k in range(3)]
 det = (colv[0][0]*(colv[1][1]*colv[2][2]-colv[1][2]*colv[2][1])
       -colv[1][0]*(colv[0][1]*colv[2][2]-colv[0][2]*colv[2][1])
       +colv[2][0]*(colv[0][1]*colv[1][2]-colv[0][2]*colv[1][1]))%p
 assert det != 0
 for i in range(3):
  for j in range(3):
   ei=[1 if a==i else 0 for a in range(3)]; ej=[1 if a==j else 0 for a in range(3)]
   assert toB(mv(A,ei,ej)) == mv(B,toB(ei),toB(ej))
 return det

def main():
 reps=[]
 # constants 1..17 except 10,11,14 (parametric) and absent 18
 for lab in list(range(1,18)):
  if lab not in (10,11,14,18): reps.append((lab,0))
 for t in [0,1,2]: reps.append((10,t))
 for t in [1,2]: reps.append((11,t))
 for t in [1,2]: reps.append((14,t))
 # As19 is As22(1) because -1=4=2^2 in F5. As22(t) takes t in F5\{1}; t=0 and nonsquare class t=2 are the two new classes.
 for t in [0,2]: reps.append((22,t))
 for lab in [19,20,21]: reps.append((lab,0))
 for t in range(5): reps.append((23,t))
 # The loop above includes 19 twice? constants range1..17 excludes 19; we add 19 once here. Count below.
 # Remove accidental duplicate labels if any (none expected: 19 appears once).
 seen_label=set(); final=[]
 for r in reps:
  if r not in seen_label: seen_label.add(r); final.append(r)
 reps=final
 rows=[];stats={}
 for idx,(lab,t) in enumerate(reps,1):
  A=make_alg(lab,t); assert assoc(A)
  z=decide_c(A,False); j=decide_c(A,True)
  a2=rank_mat([A.mult[i][j] for i in range(3) for j in range(3)],5)
  key=('Y' if z['ok'] else 'N','Y' if j['ok'] else 'N'); stats[key]=stats.get(key,0)+1
  rows.append(dict(index=idx,label=f'As{lab}({t})' if lab in (10,11,14,22,23) else f'As{lab}',
                   zpd=z['ok'],zJpd=j['ok'],dim_A2=a2,zpd_U=z['dim_U'],zpd_ker=z['dim_ker'],
                   zpd_gap=z['gap'],zJpd_U=j['dim_U'],zJpd_ker=j['dim_ker'],zJpd_gap=j['gap']))
  print(f"DIM3 q=5 idx={idx:2d} {rows[-1]['label']:9s} A2={a2} zpd={'Y' if z['ok'] else 'N'} U={z['dim_U']}/ker={z['dim_ker']} gap={z['gap']} zJpd={'Y' if j['ok'] else 'N'} U={j['dim_U']}/ker={j['dim_ker']} gap={j['gap']}")
 assert len(rows)==31, len(rows)
 assert stats=={('Y','Y'):15,('Y','N'):7,('N','N'):9}, stats
 det=check_iso_as22_1_to_as19()
 print(f"F5_ISO_CERT As22(1) ~= As19 by matrix columns (0,1,3),(1,0,0),(0,2,4), det={det}")
 print(f"DIM3_SUMMARY q=5 classes={len(rows)} source_gl_orbits=31 stats={stats} no_zJpd_not_zpd=true")
 json.dump(dict(field='F_5', source='Bekbaev-Rakhimov arXiv:2508.04104v7 Thm2 (char !=2,3)',
                classes=len(rows), stats={f'{a},{b}':v for (a,b),v in stats.items()},
                iso_certificate_As22_1_As19=dict(columns=[[0,1,3],[1,0,0],[0,2,4]],det=det), rows=rows),
           open(os.path.join(HERE,'census_dim3_f5.json'),'w'), indent=1, sort_keys=True)

if __name__=='__main__': main()
