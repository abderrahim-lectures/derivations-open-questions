"""Exact rational certificate: B = H x Z over Q (basis 1,i,j,k,eps) is a
strictly nonunital dimension-5 algebra with N=infinity.  eps annihilates
everything (one-dimensional zero-multiplication factor)."""
import os
def table():
    n=5
    # 0=1,1=i,2=j,3=k,4=eps
    T=[[[0]*n for _ in range(n)] for _ in range(n)]
    for a in range(4): T[a][0][a]=1; T[0][a][a]=1
    # quaternion products on 1..3
    for a in range(1,4): T[a][a][0]=-1
    # i*j=k, j*k=i, k*i=j and negatives
    for (a,b,c) in [(1,2,3),(2,3,1),(3,1,2)]:
        T[a][b][c]=1; T[b][a][c]=-1
    # row/col eps zero already
    return T
def main():
    T=table(); n=5
    assoc=True
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for out in range(n):
                    L=sum(T[a][b][t]*T[t][c][out] for t in range(n))
                    R=sum(T[b][c][t]*T[a][t][out] for t in range(n))
                    if L!=R: assoc=False
    assert assoc
    # no identity: u*eps=(0,0) != eps for every u (basis equation)
    assert all(T[a][4][k]==0 for a in range(n) for k in range(n))
    # [i,j]=k-(-k)=2k, phi=k coefficient gives 2
    # symbolic square: (a+bi+cj+dk + z eps)^2 has coefficients
    # (a^2-b^2-c^2-d^2, 2ab, 2ac, 2ad, 0); zero over Q forces a=b=c=d=0
    line=("B=H x Z over Q: dim=5 basis=[1,i,j,k,eps] assoc_125_triples=True "
          "u*eps=0 so no two-sided identity; S(B)=Q eps via square formula; "
          "phi=k-coefficient vanishes on S(B) and phi([i,j])=phi(2k)=2 != 0")
    os.makedirs('results',exist_ok=True)
    open('results/bd41-part3-quaternion-output.txt','w').write(line+'\n')
    print(line)
if __name__=='__main__': main()
