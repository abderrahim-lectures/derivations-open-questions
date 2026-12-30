import sys, time, json
import numpy as np

def fwt(a):
    a = a.copy()
    n = a.shape[0]
    h = 1
    while h < n:
        a = a.reshape(-1, 2, h)
        x = a[:, 0, :].copy(); y = a[:, 1, :].copy()
        a[:, 0, :] = x + y
        a[:, 1, :] = x - y
        a = a.reshape(n)
        h *= 2
    return a

def load_posets(path):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    out = []
    for line in lines[1:]:
        vals = list(map(int, line.split()))
        m = vals[0]
        rel = [(vals[1+2*i], vals[2+2*i]) for i in range(m)]
        out.append(rel)
    assert len(out) == n
    return out

def radical_products(rel):
    idx = {e:k for k,e in enumerate(rel)}
    prods = []
    for a,(i,j) in enumerate(rel):
        for b,(u,v) in enumerate(rel):
            if j == u:
                # transitivity ensures (i,v) in rel
                c = idx[(i,v)]
                prods.append((a,b,c))
    return prods

def square_zero_mask(m, prods):
    N = 1 << m
    X = np.empty((N, m), dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    for k in range(m):
        X[:, k] = (idx >> k) & 1
    # accumulate square coordinates
    sq = np.zeros((N, m), dtype=np.int64)
    # group by c maybe; m small
    for a,b,c in prods:
        sq[:, c] += X[:, a] * X[:, b]
    # over F2 parity
    sq &= 1
    return ~sq.any(axis=1)

def sumset_mask_counts(Smask):
    m = (Smask.shape[0]).bit_length()-1
    arr = Smask.astype(np.int64)
    F = fwt(arr)
    F = F * F
    G = fwt(F) // arr.shape[0]
    assert np.all(G >= 0)
    return G

def main():
    t0=time.time()
    posets = load_posets('posets6.txt')
    results=[]
    bad=[]
    for k,rel in enumerate(posets):
        m=len(rel)
        prods=radical_products(rel)
        Sm=square_zero_mask(m,prods)
        nS=int(Sm.sum())
        G=sumset_mask_counts(Sm)
        missing=int((G==0).sum())
        total=1<<m
        # has 3-chain?
        has3=False
        for (a,b) in rel:
            for (c,d) in rel:
                if b==c:
                    has3=True
        # height 2 check: max chain length
        results.append(dict(k=k,m=m,rel=rel,nS=nS,total=total,representable=int((G>0).sum()),missing=missing,has3=has3))
        if missing>0:
            bad.append(k)
            print("MISSING k",k,"m",m,"nS",nS,"missing",missing,rel, flush=True)
        if k % 40 == 0:
            print("progress",k,"m",m,"missing",missing,"t",round(time.time()-t0,1), flush=True)
    with open('posets6_f2_results.json','w') as f:
        json.dump(results,f)
    from collections import Counter
    print("down",len(results),"total missing posets",len(bad))
    print("m distribution", Counter(r['m'] for r in results))
    print("missing distribution", Counter(r['missing']>0 for r in results))
    print("by has3", Counter((r['has3'],r['missing']>0) for r in results))
    print("time",time.time()-t0)
if __name__=='__main__':
    main()
