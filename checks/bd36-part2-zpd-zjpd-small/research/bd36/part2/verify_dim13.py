#!/usr/bin/env python3
"""Independent exact verification of the dimension-13 unital F_2 algebra zpd but not zJpd."""
import os,sys,json,subprocess
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,'..','..','..'))
DEC=os.path.join(ROOT,'.scratch','bd36','part2','decide')
H=[1,2,132,136,16]
N=13

def construct():
 n=N; M=[[[0]*n for _ in range(n)] for _ in range(n)]
 # basis: e=0,f=1,x0=2,x1=3,x2=4,y0=5,y1=6,y2=7,u0..u4=8..12
 M[0][0][0]=1; M[1][1][1]=1
 X=list(range(2,5)); Y=list(range(5,8)); U=list(range(8,13))
 for x in X: M[0][x][x]=1; M[x][1][x]=1
 for y in Y: M[1][y][y]=1; M[y][0][y]=1
 for u in U: M[0][u][u]=1; M[u][0][u]=1
 c=0
 for x in X:
  for y in Y:
   for z in range(5):
    M[x][y][8+z]=(H[z]>>c)&1
   c+=1
 return M

def mulmask(xm,ym,M):
 out=0
 for a in range(N):
  if (xm>>a)&1:
   for b in range(N):
    if (ym>>b)&1:
     for c in range(N):
      if M[a][b][c]: out^=1<<c
 return out

def add_span(basis,v):
 while v:
  p=v.bit_length()-1
  if p in basis: v^=basis[p]
  else: basis[p]=v; return True
 return False

def assoc_ok(M):
 for i in range(N):
  for j in range(N):
   for k in range(N):
    for t in range(N):
     L=sum(M[i][j][q]*M[q][k][t] for q in range(N))%2
     R=sum(M[j][k][q]*M[i][q][t] for q in range(N))%2
     if L!=R:return False
 return True

def idempotent_generation(M):
 # explicit idempotents e,f,e+x_i,f+y_j
 ids=[1<<0,1<<1]+[(1<<0)^(1<<i) for i in range(2,5)]+[(1<<1)^(1<<i) for i in range(5,8)]
 for v in ids: assert mulmask(v,v,M)==v,(v,mulmask(v,v,M))
 basis={}
 for v in ids: add_span(basis,v)
 while True:
  B=list(basis.values()); old=len(basis)
  for x in B:
   for y in B: add_span(basis,mulmask(x,y,M))
  if len(basis)==old: break
 return len(basis),ids

def decC(M,jordan):
 parts=[]
 for i in range(N):
  for j in range(N): parts.append(' '.join(str(M[i][j][k]) for k in range(N)))
 inp=f"2 {N} {1 if jordan else 0}\n"+' '.join(parts)+'\n'
 o=list(map(int,subprocess.check_output([DEC],input=inp.encode()).decode().split()))
 return dict(rank=o[3],dim_ker=o[4],dim_U=o[5],ok=bool(o[6]),gap=o[4]-o[5])

def rref_nullspace(rows,n):
 R=[v for v in rows if v]; piv=[]; r=0
 for c in range(n):
  q=next((i for i in range(r,len(R)) if (R[i]>>c)&1),None)
  if q is None: continue
  R[r],R[q]=R[q],R[r]
  for i in range(len(R)):
   if i!=r and ((R[i]>>c)&1): R[i]^=R[r]
  piv.append(c); r+=1
  if r==len(R): break
 free=[c for c in range(n) if c not in piv]
 out=[]
 for f in free:
  v=1<<f
  for i,pc in enumerate(piv):
   if (R[i]>>f)&1: v|=1<<pc
  out.append(v)
 return out

def verify_witness(M):
 # pair index map
 ps=[(i,j) for i in range(N) for j in range(i+1,N)]
 pidx={ij:k for k,ij in enumerate(ps)}
 phi=1<<pidx[(2,7)]
 T=(1<<pidx[(2,7)])^(1<<pidx[(3,5)])^(1<<pidx[(4,6)])
 # beta(T)=0
 betaT=[0]*N
 for p,(i,j) in enumerate(ps):
  if (T>>p)&1:
   for k in range(N): betaT[k]^=M[i][j][k]^M[j][i][k]
 assert not any(betaT)
 # phi(T)=1
 assert ((phi&T).bit_count()&1)==1
 # admissible: phi(x,y)=x_2 y_7 + x_7 y_2 vanishes whenever [x,y]=0
 ce=[[0]*N for _ in range(N)]
 for i in range(N):
  for l in range(N):
   v=0
   for k in range(N):
    if M[i][l][k]^M[l][i][k]: v|=1<<k
   ce[i][l]=v
 checked=0
 for x in range(1,1<<N):
  rows=[0]*N
  for l in range(N):
   col=0
   for i in range(N):
    if (x>>i)&1: col^=ce[i][l]
   for k in range(N):
    if (col>>k)&1: rows[k]|=1<<l
  for y in rref_nullspace(rows,N):
   checked+=1
   val=(((x>>2)&1)&((y>>7)&1))^(((x>>7)&1)&((y>>2)&1))
   assert val==0,(x,y)
 return checked,phi,T

def main():
 M=construct(); assert assoc_ok(M)
 # unit check on all basis; by bilinearity this proves unit on all elements
 one=(1<<0)^(1<<1)
 for i in range(N): assert mulmask(one,1<<i,M)==(1<<i) and mulmask(1<<i,one,M)==(1<<i)
 gen_dim, ids=idempotent_generation(M); assert gen_dim==N
 zp=decC(M,False); zj=decC(M,True)
 assert zp['ok'] and not zj['ok'] and zj['gap']==1
 checked,phi,T=verify_witness(M)
 print(f"DIM13 field=F_2 dim={N} associative_basis_triples={N**3} unit=ok")
 print(f"DIM13 explicit_idempotents={len(ids)} generated_dim={gen_dim} (idempotent-generated => zpd)")
 print(f"DIM13 full_zpd={zp}")
 print(f"DIM13 full_zJpd={zj}")
 print(f"DIM13 witness phi(x0,y2)=1 T=x0^y2+x1^y0+x2^y1 admissible_zero_pair_generators_checked={checked} beta(T)=0 phi(T)=1")
 print('DIM13_SUMMARY unital F2 dim13 zpd-not-zJpd=zLpd certified; improves dim220')
 json.dump(dict(field='F_2',dimension=N,H=H,basis='e,f,x0,x1,x2,y0,y1,y2,u0,u1,u2,u3,u4',
                associative_basis_triples=N**3,idempotent_generators=ids,
                idempotent_generated_dimension=gen_dim,full_zpd=zp,full_zJpd=zj,
                witness=dict(phi_pair=[2,7],T_pairs=[[2,7],[3,5],[4,6]],beta_T=0,phi_T=1,
                             zero_pair_generators_checked=checked),
                sparse_table=[[i,j,k] for i in range(N) for j in range(N) for k in range(N) if M[i][j][k]]),
           open(os.path.join(HERE,'dim13_certificate_checked.json'),'w'),indent=1,sort_keys=True)
if __name__=='__main__': main()
