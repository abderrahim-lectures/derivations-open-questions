import itertools
# D=F2 elements 0,1; functions represented tuples of outputs over ordered inputs
els=[0,1]; pairs=list(itertools.product(els,repeat=2))
# unary tuple length2 for inputs 0,1; binary tuple len4 for pairs (0,0),(0,1),(1,0),(1,1)
def add(a,b): return (a+b)%2
def mul(a,b): return (a*b)%2
def neg(a): return a # char2

def unary_values(f): return list(f)
def bin_values(f): return list(f)

def eval_identity(a,b,E,F,G,H):
    # E,G unary tuples; F,H binary tuples indexed pairs.index((y,z))
    for x,y,z in itertools.product(els,repeat=3):
        Ex=E[x]; Gy=G[z]; # careful G(z)
        term1=mul(mul(a,x), F[pairs.index((y,z))])
        term2=mul(mul(Ex,y), G[z])
        term3=mul(mul(H[pairs.index((x,y))],z), b)
        if add(add(term1,term2),term3)!=0: return False
    return True

def constzeros(t): return all(v==0 for v in t)
def is_const(t,c): return all(v==c for v in t)

def predicted(a,b,E,F,G,H):
    # a,b are elements for original equation
    valsE=E; valsG=G; valsF=F; valsH=H
    if a==0 and b==0:
        return constzeros(G) or constzeros(E)  # F,H arbitrary
    if a==0 and b==1:
        # E y G + H z b=0 -> E y (G b^-1)+H z=0 ; b=1
        if constzeros(E):
            return constzeros(H) # G arbitrary, F arbitrary
        else:
            q=G[1] # G(1)
            if not all(G[z]==mul(q,z) for z in els): return False
            # H(x,y)=-E(x)yq = E(x)yq char2
            for x,y in pairs:
                if H[pairs.index((x,y))]!=mul(mul(E[x],y),q): return False
            return True
    if a==1 and b==0:
        # x F + E y G=0 (a=1)
        # E normalized same
        if constzeros(G):
            return constzeros(F) # E,H arbitrary
        else:
            c=E[1] # E(1)
            if not all(E[x]==mul(x,c) for x in els): return False
            for y,z in pairs:
                if F[pairs.index((y,z))] != mul(c,mul(y,G[z])): return False # neg=same char2
            return True
    # a=b=1
    e=E[1]
    h=[H[pairs.index((1,y))] for y in els]
    # Family I
    fam1 = all(E[x]==mul(x,e) for x in els)
    if fam1:
        # H=x h(y)
        fam1H=all(H[pairs.index((x,y))]==mul(x,h[y]) for x,y in pairs)
        fam1F=all(F[pairs.index((y,z))]==add(mul(mul(e,y),G[z]), mul(h[y],z)) for y,z in pairs) # minus plus char2
        fam1 = fam1H and fam1F
    # Family II
    q=G[1]
    fam2 = all(G[z]==mul(q,z) for z in els)
    if fam2:
        # F=-e y qz -h(y)z char2 plus
        fam2F=all(F[pairs.index((y,z))]==add(mul(mul(mul(e,y),q),z), mul(h[y],z)) for y,z in pairs)
        # H=x h - (E-xe)yq = xh + ...
        fam2H=all(H[pairs.index((x,y))]==add(mul(x,h[y]), mul(mul(add(E[x],mul(x,e)),y),q)) for x,y in pairs)
        fam2=fam2F and fam2H
    return fam1 or fam2

def classify_and_compare():
    unaries=[(u,v) for u,v in itertools.product(els,repeat=2)]
    binaries=[tuple(t) for t in itertools.product(els,repeat=4)]
    total=0; brute=[]; mism=0
    for a,b in itertools.product(els,repeat=2):
        cnt=0
        for E in unaries:
          for G in unaries:
            for F in binaries:
              for H in binaries:
                ok=eval_identity(a,b,E,F,G,H)
                pr=predicted(a,b,E,F,G,H)
                if ok!=pr:
                    mism+=1
                    if mism<10: print('MISMATCH',a,b,E,G,F,H,ok,pr)
                if ok: cnt+=1; total+=1
        print('a,b',a,b,'solutions',cnt)
    print('total solutions',total,'mismatches',mism)

if __name__=='__main__': classify_and_compare()
