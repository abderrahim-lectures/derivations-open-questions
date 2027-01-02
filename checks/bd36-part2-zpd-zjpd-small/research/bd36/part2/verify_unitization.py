#!/usr/bin/env python3
import os,sys,json,subprocess
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,'..','..','..'))
DEC=os.path.join(ROOT,'.scratch','bd36','part2','decide')
c=json.load(open(os.path.join(HERE,'unitization13-certificate.json')))
assert c['idempotent_generated_dimension']==12 and c['idempotent_count']==65 and c['I_squared_dimension']==12
n=12; mI=[[[0]*n for _ in range(n)] for _ in range(n)]
for i,j,k in c['nonunital_sparse_table']: mI[i][j][k]^=1
n2=13; mU=[[[0]*n2 for _ in range(n2)] for _ in range(n2)]
for i in range(n2): mU[0][i][i]=1; mU[i][0][i]=1
for i in range(n):
 for j in range(n):
  for k in range(n): mU[i+1][j+1][k+1]=mI[i][j][k]
sp=sorted([[i,j,k] for i in range(n2) for j in range(n2) for k in range(n2) if mU[i][j][k]])
assert sp==sorted(c['unit_first_unital_sparse_table'])
def dec(m,j):
 n=len(m);parts=[]
 for i in range(n):
  for k in range(n): parts.append(' '.join(str(m[i][k][t]) for t in range(n)))
 inp=f'2 {n} {j}\n'+' '.join(parts)+'\n'
 o=list(map(int,subprocess.check_output([DEC],input=inp.encode()).decode().split()))
 return dict(rank=o[3],ker=o[4],U=o[5],ok=bool(o[6]),gap=o[4]-o[5])
zI=dec(mI,0); zU=dec(mU,0)
assert not zI['ok'] and zI['gap']==1 and zU['ok']
print(f"UNITIZATION_CORRECTION I_dim=12 I_zpd={zI} I_hash_zpd={zU} table_39_entries_match=true idempotent_generated_dim12=true_not_zpd")
