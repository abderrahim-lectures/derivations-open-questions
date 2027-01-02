#!/usr/bin/env python3
"""Exact dimension-2 associative algebra orbit census over F_2."""
import os,sys,itertools,json,subprocess
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,'..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'research','bd36'))
from zpd_core import Algebra
DEC=os.path.join(ROOT,'.scratch','bd36','part2','decide')
def decide_c(A,j):
 n=2;p=2;parts=[]
 for i in range(2):
  for k in range(2): parts.append(' '.join(str(A.mult[i][k][t]) for t in range(2)))
 inp=f"2 2 {1 if j else 0}\n"+' '.join(parts)+'\n'
 o=list(map(int,subprocess.check_output([DEC],input=inp.encode()).decode().split()))
 return dict(rank=o[3],dim_ker=o[4],dim_U=o[5],ok=bool(o[6]),gap=o[4]-o[5])
def assoc(m):
 for i in range(2):
  for j in range(2):
   for k in range(2):
    for t in range(2):
     L=sum(m[i][j][q]*m[q][k][t] for q in range(2))%2
     R=sum(m[j][k][q]*m[i][q][t] for q in range(2))%2
     if L!=R:return False
 return True
def invert(A):
 a,b,c,d=A
 det=(a*d-b*c)%2
 if not det:return None
 return (d,b,c,a)
def trans(m,A,B):
 # A=M row-major M[i][a], B=N=M^-1; c'_{pq}^r = sum M[i,a]M[j,b] c_{ij}^k N[r,k]
 M=[[A[i*2+a] for i in range(2)] for a in range(2)]
 N=[[B[r*2+k] for k in range(2)] for r in range(2)]
 out=[[[0]*2 for _ in range(2)] for __ in range(2)]
 for p in range(2):
  for q in range(2):
   for r in range(2):
    s=0
    for i in range(2):
     for j in range(2):
      for k in range(2):
       s += M[p][i]*M[q][j]*m[i][j][k]*N[r][k]
    out[p][q][r]=s%2
 return out
def key(m): return tuple(m[i][j][k] for i in range(2) for j in range(2) for k in range(2))
def main():
 gls=[]
 for bits in range(16):
  A=tuple((bits>>i)&1 for i in range(4))
  B=invert(A)
  if B is not None:gls.append((A,B))
 assert len(gls)==6
 seen=set();reps=[];labeled=0;stats={}
 for code in range(256):
  m=[[[0]*2 for _ in range(2)] for __ in range(2)]
  c=code
  for i in range(2):
   for j in range(2):
    for k in range(2): m[i][j][k]=c&1;c>>=1
  if not assoc(m):continue
  labeled+=1
  K=key(m)
  if K in seen:continue
  orb=set()
  for A,B in gls:
   m2=trans(m,A,B); assert assoc(m2); orb.add(key(m2))
  seen|=orb
  A=Algebra(2,m); z=decide_c(A,False);j=decide_c(A,True)
  st=('Y' if z['ok'] else 'N','Y' if j['ok'] else 'N');stats[st]=stats.get(st,0)+1
  reps.append(dict(index=len(reps)+1,orbit=len(orb),code=code,commutative=all(m[i][j]==m[j][i] for i in range(2) for j in range(2)),
                   zpd=z['ok'],zJpd=j['ok'],zpd_U=z['dim_U'],zpd_ker=z['dim_ker'],zpd_gap=z['gap'],
                   zJpd_U=j['dim_U'],zJpd_ker=j['dim_ker'],zJpd_gap=j['gap']))
 print(f"DIM2_SUMMARY q=2 labeled_assoc={labeled} isom_classes={len(reps)} orbit_sum={sum(r['orbit'] for r in reps)} stats={stats}")
 for r in reps: print('DIM2 q=2 '+json.dumps(r,sort_keys=True))
 assert labeled==28 and len(reps)==8 and sum(r['orbit'] for r in reps)==28
 assert stats=={('Y','Y'):6,('N','Y'):2},stats
 json.dump(dict(field='F_2',labeled_associative_tables=labeled,gl_orbits=8,
                stats={f'{a},{b}':v for (a,b),v in stats.items()},classes=reps),
           open(os.path.join(HERE,'census_dim2_f2.json'),'w'),indent=1,sort_keys=True)
if __name__=='__main__':main()
