import sympy as sp
a,b,c=sp.symbols('a b c')
n=3
def E(i,j):
    M=sp.zeros(n,n); M[i-1,j-1]=1; return M
# word tuples for S3 indexed by permutation tuple (sigma(1),sigma(2),sigma(3))
perms=[(1,2,3),(1,3,2),(2,1,3),(2,3,1),(3,1,2),(3,2,1)]
def ev(tup):
    arr={1:tup[0],2:tup[1],3:tup[2]}
    return {p:arr[p[0]]*arr[p[1]]*arr[p[2]] for p in perms}
def check(name,tup, expected_nonzero):
    vals=ev(tup)
    print('---',name)
    ok=True
    for p,v in vals.items():
        if v!=sp.zeros(n,n):
            if p not in expected_nonzero or v!=expected_nonzero[p]:
                ok=False
            print('  ',p,v)
    for p,e in expected_nonzero.items():
        if vals[p]!=e:
            ok=False; print(' MISMATCH expected',p,e,'got',vals[p])
    print('  OK' if ok else '  FAIL')
    assert ok

# support probes: for each sigma, a_j=E_{sigma^{-1}(j)}; should isolate sigma with E12
inv={p:tuple(p.index(i)+1 for i in range(1,4)) for p in perms}
# simpler inverse of tuple p: invp where invp[p[k]-1]=k+1
def inv_perm(p):
    q=[0,0,0]
    for k,val in enumerate(p): q[val-1]=k+1
    return tuple(q)
for sg in perms:
    ip=inv_perm(sg)
    seq={1:E(1,1),2:E(1,2),3:E(2,2)}
    tup=tuple(seq[ip[j-1]] for j in (1,2,3))
    # a_j = e_{sigma^{-1}(j)} with e=(E11,E12,E22)
    check(f'support sigma={sg}',tup,{sg:E(1,2)})

# transpositions
check('tau12', (E(1,2)+E(2,3), a*E(1,2)-b*E(2,3), E(3,3)), {(1,2,3):-b*E(1,3),(2,1,3):a*E(1,3)})
check('tau23', (E(1,1), E(1,2)+E(2,3), a*E(1,2)-b*E(2,3)), {(1,2,3):-b*E(1,3),(1,3,2):a*E(1,3)})
check('tau13', (E(1,2)+E(2,3), E(2,2), a*E(1,2)-b*E(2,3)), {(1,2,3):-b*E(1,3),(3,2,1):a*E(1,3)})

# 3-cycles
check('rho132(word 312), also (23)', (E(1,1), E(1,2), E(2,2)-c*E(1,1)), {(1,2,3):E(1,2),(1,3,2):-c*E(1,2),(3,1,2):-c*E(1,2)})
check('rho123(word 231), also (12)', (E(1,1)-c*E(2,2), E(1,2), E(2,2)), {(1,2,3):E(1,2),(2,1,3):-c*E(1,2),(2,3,1):-c*E(1,2)})
print('ALL SYMBOLIC MATRIX PROBES PASSED')
