import sys, json, time, numpy as np
sys.path.insert(0,'research/bd41-part2')
from monomial_scan import enumerate_word_sets, check_word_set

out=[]
for name,alpha in [('2gen',('x','y')),('3gen',('x','y','z'))]:
    levels=list(enumerate_word_sets(alpha,10))
    d,level=levels[-1]
    print(name,'level dim',d,'count',len(level),flush=True)
    t=time.time(); hits=[]
    for W in level:
        cert=check_word_set(W,2)
        if cert is not None: hits.append(cert)
    print(name,'F2 hits',len(hits),'sec',time.time()-t,flush=True)
    out.append({'name':name,'dim':10,'count':len(level),'hits':hits})
json.dump(out,open('research/bd41-part2/monomial_dim10_f2.json','w'),indent=1)
for blk in out:
    for h in blk['hits'][:20]:
        print(blk['name'],'W=',''.join(w+',' for w in h['W']))
