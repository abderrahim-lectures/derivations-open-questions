"""Verify the stored 7-dimensional strictly nonunital F2 example."""
import json, itertools, numpy as np, sys
from analyze_f2_dim8 import has_inf
M=np.array(json.load(open('results/bd41-part2-f2-strict7.json'))['table'],dtype=np.int64)
d=7;p=2
# assoc
for i in range(d):
 for j in range(d):
  for k in range(d):
   lv=np.zeros(d,dtype=np.int64); rv=np.zeros(d,dtype=np.int64)
   for l in range(d):
    lv=(lv+int(M[i,j,l])*M[l,k])%p; rv=(rv+int(M[j,k,l])*M[i,l])%p
   assert np.array_equal(lv,rv)
def mul(a,b):
 out=np.zeros(d,dtype=np.int64)
 for i in range(d):
  if a[i]:
   for j in range(d):
    if b[j]: out=(out+int(a[i])*int(b[j])*M[i,j])%p
 return out
X=[np.array([(m>>i)&1 for i in range(d)],dtype=np.int64) for m in range(1<<d)]
ids=[v for v in X if all(np.array_equal(mul(v,w),w) and np.array_equal(mul(w,v),w) for w in X)]
left=[v for v in X if all(np.array_equal(mul(v,w),w) for w in X)]
right=[v for v in X if all(np.array_equal(mul(w,v),w) for w in X)]
assert len(ids)==len(left)==len(right)==0
inf,sp,Sc,cd,phi=has_inf(M,p)
assert inf
print('F2 strict nonunital dim7: assoc PASS; no left/right/two-sided identity; S_count',Sc,
      'spanS_dim',sp,'comm_dim',cd,'N=infinity; witness phi',phi.tolist())
