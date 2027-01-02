import subprocess,sys,itertools,os,json
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'research', 'bd36'))
from zpd_core import Algebra
DEC=os.path.join(ROOT,'.scratch','bd36','part2','decide')
def decide(A,mode):
 n=A.n;p=A.p
 parts=[]
 for i in range(n):
  for j in range(n): parts.append(' '.join(str(A.mult[i][j][k]) for k in range(n)))
 inp=f"{p} {n} {mode}\n"+' '.join(parts)+"\n"
 out=list(map(int,subprocess.check_output([DEC],input=inp.encode()).decode().split()))
 return out

def comps(sumv, count):
 if count==1:
  yield (sumv,)
 else:
  for x in range(sumv+1):
   for rest in comps(sumv-x,count-1): yield (x,)+rest

def offdiag_matrices(k,total):
 pairs=[(i,j) for i in range(k) for j in range(k) if i!=j]
 for vals in comps(total,len(pairs)):
  yield {pairs[t]:vals[t] for t in range(len(pairs))}

def build_rsq(k,d):
 n=k+sum(d.values())
 m=[[[0]*n for _ in range(n)] for _ in range(n)]
 for i in range(k): m[i][i][i]=1
 pos={};idx=k
 for (i,j),dim in d.items():
  for r in range(dim):
   pos[(i,j,r)]=idx; b=idx; idx+=1
   m[i][b][b]=1; m[b][j][b]=1
 assert idx==n
 name='rsq_k%d_'%k + ','.join(f'{i}{j}:{d[(i,j)]}' for i in range(k) for j in range(k) if i!=j and d[(i,j)])
 return Algebra(2,m,name)

def build_j2_1(k,d,target,patt):
 # d dict dims, target=(s,t), patt list bits for each basis tensor landing target
 arrows={}
 idx=k; n=k+sum(d.values())+1; u=n-1
 m=[[[0]*n for _ in range(n)] for _ in range(n)]
 for i in range(k): m[i][i][i]=1
 for (i,j),dim in d.items():
  for r in range(dim):
   b=idx; arrows[(i,j,r)]=idx; idx+=1
   m[i][b][b]=1; m[b][j][b]=1
 # u in corner s,t
 m[target[0]][u][u]=1; m[u][target[1]][u]=1
 # build list tensors (i,j,r,j2,k,r2) landing target
 tens=[]
 for (i,j),d1 in d.items():
  if d1==0: continue
  for (j2,l),d2 in d.items():
   if j2!=j or d2==0: continue
   if (i,l)!=target: continue
   for r in range(d1):
    for r2 in range(d2):
     tens.append((i,j,r,l,r2))
 assert len(tens)==len(patt)
 for bit,item in zip(patt,tens):
  i,j,r,l,q=item
  # second arrow has source j (the middle), dest l, index q
  if bit:
   a=arrows[(i,j,r)]; b=arrows[(j,l,q)]
   m[a][b][u]^=1
 name=f'j2_k{k}_target{target}_' + ''.join(map(str,patt))+'_'+','.join(f'{i}{j}:{d[(i,j)]}' for i in range(k) for j in range(k) if i!=j and d[(i,j)])
 return Algebra(2,m,name)

def build_j2_s2_cycle():
 # k=2, arrows x 0->1, y 1->0, J2 span u=xy (0 corner), v=yx (1 corner)
 n=6;m=[[[0]*n for _ in range(n)] for _ in range(n)]
 m[0][0][0]=1;m[1][1][1]=1
 # x=2, y=3, u=4, v=5
 m[0][2][2]=1;m[2][1][2]=1
 m[1][3][3]=1;m[3][0][3]=1
 m[2][3][4]=1;m[3][2][5]=1
 m[0][4][4]=1;m[4][0][4]=1
 m[1][5][5]=1;m[5][1][5]=1
 return Algebra(2,m,'j2_s2_cycle')

def check_assoc(A):
 n=A.n;p=A.p;M=A.mult
 for i in range(n):
  for j in range(n):
   for k in range(n):
    ab=M[i][j];bc=M[j][k]
    for t in range(n):
     L=sum(ab[q]*M[q][k][t] for q in range(n))%p
     R=sum(bc[q]*M[i][q][t] for q in range(n))%p
     if L!=R:return False
 return True

def mul_direct(A,B):
 n=A.n;m=B.n;d=n+m;p=2
 M=[[[0]*d for _ in range(d)] for _ in range(d)]
 for i in range(n):
  for j in range(n):
   for k in range(n): M[i][j][k]=A.mult[i][j][k]
 for i in range(m):
  for j in range(m):
   for k in range(m): M[n+i][n+j][n+k]=B.mult[i][j][k]
 return Algebra(2,M,A.name+'+'+B.name)

def mat_alg_M2_over_F2():
 # M2(F2) standard
 n=4;M=[[[0]*4 for _ in range(4)] for _ in range(4)]
 def idx(i,j):return i*2+j
 for i in range(2):
  for j in range(2):
   for k in range(2):
    for l in range(2):
     if j==k:M[idx(i,j)][idx(k,l)][idx(i,l)]=1
 return Algebra(2,M,'M2(F2)')

def F2_pow(m):
 n=m;M=[[[0]*n for _ in range(n)] for _ in range(n)]
 for i in range(n):M[i][i][i]=1
 return Algebra(2,M,f'F2^{m}')

def candidates(n):
 out=[]
 # semisimple
 if n>=4:
  A=F2_pow(n)
  out.append(A)
  if n>=4:
   B=F2_pow(n-4)
   if n-4==0: out.append(mat_alg_M2_over_F2())
   else: out.append(mul_direct(mat_alg_M2_over_F2(),B))
 # basic k>=2
 for k in range(2,n+1):
  Jdel=n-k
  # rsq J²=0
  for d in offdiag_matrices(k,Jdel):
   out.append(build_rsq(k,d))
  # s=1
  if Jdel>=1:
   a=Jdel-1
   for d in offdiag_matrices(k,a):
    # possible target corners from pairs of arrows
    possible=set()
    for (i,j),d1 in d.items():
     if d1==0:continue
     for (j2,l),d2 in d.items():
      if j2==j and d2>0: possible.add((i,l))
    for target in sorted(possible):
     tens=[]
     for (i,j),d1 in d.items():
      if d1==0:continue
      for (j2,l),d2 in d.items():
       if j2==j and d2>0 and (i,l)==target:
        for r in range(d1):
         for q in range(d2): tens.append((i,j,r,l,q))
     if not tens: continue
     for bits in range(1,1<<len(tens)):
      patt=[(bits>>q)&1 for q in range(len(tens))]
      out.append(build_j2_1(k,d,target,patt))
  # s=2 only n=6,k=2,Jdel4,a2 opposite cycle
  if n==6 and k==2 and Jdel==4:
   # check all d with a=2 and opposite pair both >0; only d01=d10=1
   out.append(build_j2_s2_cycle())
 return out

if __name__=='__main__':
 allres={}
 for n in [4,5,6]:
  cands=candidates(n)
  seen={};uniq=[];assoc_bad=0
  for A in cands:
   key=tuple(tuple(tuple(c) for c in row) for row in A.mult)
   if key in seen: continue
   if not check_assoc(A):
    assoc_bad+=1; print('BAD ASSOC',A.name); continue
   seen[key]=A.name;uniq.append(A)
  stats={}; diffs=[]
  for A in uniq:
   z=decide(A,0);j=decide(A,1)
   k=(z[6],j[6]);stats[k]=stats.get(k,0)+1
   if z[6]==1 and j[6]==0: diffs.append(A.name)
  assert assoc_bad==0 and len(diffs)==0
  assert stats=={(1,1):len(uniq)}, stats
  exp_raw={4:12,5:42,6:187}[n]; exp_uniq={4:11,5:41,6:186}[n]
  assert len(cands)==exp_raw and len(uniq)==exp_uniq, (len(cands),len(uniq))
  allres[n]=dict(raw_candidates=len(cands), distinct_exact_tables=len(uniq),
                 bad_assoc=assoc_bad, stats={f'{a},{b}':v for (a,b),v in stats.items()},
                 zpd_not_zJpd=len(diffs))
  print(f"UNITAL_F2 n={n} raw_candidates={len(cands)} distinct_exact_tables={len(uniq)} bad_assoc={assoc_bad} stats(zpd,zJpd)={stats} forward={len(diffs)}")
 json.dump(allres, open(os.path.join(HERE,'unital_f2_zpd_candidates.json'),'w'), indent=1, sort_keys=True)
 print('UNITAL_F2_SUMMARY all zpd candidates in dimensions 4,5,6 are zJpd; lower bound >=7')
