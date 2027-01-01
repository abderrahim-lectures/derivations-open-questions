"""Verify the local filtered F_3 dim-7 SAT model model_f3_n7_2111111.json exactly."""
import json, itertools, os, sys
def verify(path='research/bd41-part3/model_f3_n7_2111111.json'):
    d=json.load(open(path)); p=3; deg=d['deg']; n=len(deg); tab=d['table']; phi=d['phi']
    def mul(a,b):
        c=[0]*n
        for i in range(n):
            if a[i]:
                for j in range(n):
                    if b[j]:
                        for k in range(n):
                            if tab[i][j][k]:
                                c[k]=(c[k]+a[i]*b[j]*tab[i][j][k])%p
        return tuple(c)
    assoc_bad=0
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for out in range(n):
                    L=sum(tab[i][j][t]*tab[t][k][out] for t in range(n))%p
                    R=sum(tab[j][k][t]*tab[i][t][out] for t in range(n))%p
                    if L!=R: assoc_bad+=1
    elems=list(itertools.product(range(p),repeat=n))
    S=[]; viol=[]
    def ph(a): return sum(phi[i]*a[i] for i in range(n))%p
    for a in elems:
        if mul(a,a)==(0,)*n:
            S.append(a)
            if ph(a)!=0: viol.append(a)
    comm=[]
    for i in range(n):
        for j in range(i+1,n):
            ei=[0]*n; ej=[0]*n; ei[i]=1; ej[j]=1
            c=tuple((mul(tuple(ei),tuple(ej))[k]-mul(tuple(ej),tuple(ei))[k])%p for k in range(n))
            val=ph(c)
            if val: comm.append((i,j,val))
    ids=0
    for u in elems:
        ok=True
        for i in range(n):
            ei=[0]*n; ei[i]=1; ei=tuple(ei)
            if mul(u,ei)!=ei or mul(ei,u)!=ei: ok=False; break
        if ok: ids+=1
    assert assoc_bad==0 and len(S)==27 and not viol and comm and ids==0
    line=(f"local F_3 dim-7 model: deg={deg} phi={phi} assoc_bad={assoc_bad} "
          f"|S|={len(S)} phi_nonzero_on_S={len(viol)} comm_witness={comm[:2]} identities={ids}")
    os.makedirs('results',exist_ok=True)
    open('results/bd41-part3-local-dim7-output.txt','w').write(line+'\n')
    print(line)
if __name__=='__main__':
    verify(sys.argv[1] if len(sys.argv)>1 else 'research/bd41-part3/model_f3_n7_2111111.json')
