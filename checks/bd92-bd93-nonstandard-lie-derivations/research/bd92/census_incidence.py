"""Census of incidence algebras of small posets over F_3 for BD-92/BD-93."""
import sys, time, json
from itertools import combinations
from finite_algebra import *
from analyze_algebra import analyze
from spaces import *

def posets(n):
    # all partial orders on labeled {0..n-1}: subsets of all ordered pairs i!=j, transitively closed, antisymmetric
    pairs=[(i,j) for i in range(n) for j in range(n) if i!=j]
    res=set()
    for mask in range(1<<len(pairs)):
        rel=set()
        for k,(i,j) in enumerate(pairs):
            if mask>>k & 1: rel.add((i,j))
        # transitive closure
        changed=True
        while changed:
            changed=False
            for (a,b) in list(rel):
                for (c,d) in list(rel):
                    if b==c and (a,d) not in rel:
                        rel.add((a,d)); changed=True
        if any((i,i) in rel for i in range(n)): continue
        # rel is already transitively closed; check antisym (no cycles)
        res.add(frozenset(rel)|frozenset((i,i) for i in range(n)))
    return sorted(res,key=lambda s:(len(s),sorted(s)))

def incidence_algebra(p,P,n):
    rel=sorted(P)  # includes diagonals
    idx={r:k for k,r in enumerate(rel)}
    d=len(rel)
    mt=[[[0]*d for _ in range(d)] for _ in range(d)]
    for (i,j) in rel:
        for (k,l) in rel:
            if j==k:
                mt[idx[(i,j)]][idx[(k,l)]][idx[(i,l)]]=1
    # unit = sum e_ii
    unit=[0]*d
    for i in range(n): unit[idx[(i,i)]]=1
    names=[f"e{i}{j}" for (i,j) in rel]
    return Algebra(p,d,mt,names,unit=tuple(unit)), idx, rel

def subset_e_idempotent(n, idx, S):
    d=max(idx.values())+1
    v=[0]*d
    for i in S: v[idx[(i,i)]]=1
    return tuple(v)

def main(p=3, n=4, do_spaces_for_all=False, verbose=False):
    Ps=posets(n)
    print(f"# posets on {n}: {len(Ps)}")
    rows=[]
    for pi,P in enumerate(Ps):
        A,idx,rel=incidence_algebra(p,P,n)
        d=A.d
        # connected components of P (for info)
        for mask in range(1,1<<n-1): # nonempty proper? range excludes full? 1..(2^n-2)
            S=[i for i in range(n) if mask>>i&1]
            T=[i for i in range(n) if not (mask>>i&1)]
            e=subset_e_idempotent(n,idx,S)
            if A.mul(e,e)!=e: continue
            out=analyze(A,e,do_R=False,do_spaces=True,verbose=False)
            if not out['cond2']: continue
            # compute A-D flags manually with R: incidence algebras always R=full; check quickly by assumption later
            ce=out['central_ideals']
            # (3),(4) are (bool,m0)
            c3=out['3'][0] if out['3'] is not None else None
            c4=out['4'][0] if out['4'] is not None else None
            any_A_D = out['D'] or out['A'] or out['B'] or out['C']
            all_false_1_4 = (not out['1']) and (not out['2']) and (c3 is False) and (c4 is False)
            # i,ii for Thm5.3: (eAe=R or Z(fAf)=Z(A)f) and (fAf=R or Z(eAe)=Z(A)e)
            i_flag = out['R_eq']['eAe'] or out['Z_match']['f']
            ii_flag = out['R_eq']['fAf'] or out['Z_match']['e']
            rec={'poset':sorted(P),'S':S,'d':d,'peirce':out['dims'],'cond2':out['cond2'],
                 'cent':{'e':out['central_ideals']['eAe'][0],'f':out['central_ideals']['fAf'][0]},
                 '3':c3,'4':c4,'A':out['A'],'B':out['B'],'C':out['C'],'D':out['D'],
                 'i':i_flag,'ii':ii_flag,
                 'Zmatch':out['Z_match'],'R':out['R_eq'],'cond41':out['cond41'],
                 'any_AD':any_A_D,'all_false_1_4':all_false_1_4}
            if (any_A_D and all_false_1_4) or (i_flag and ii_flag and all_false_1_4) or do_spaces_for_all:
                t=time.time(); sp=derivation_summary(A,e); rec['spaces']=sp; rec['time']=time.time()-t
                if verbose or (any_A_D and all_false_1_4):
                    print("CAND",rec['poset'],"S",S,"peirce",out['dims'],"AD",out['A'],out['B'],out['C'],out['D'],
                          "1-4",out['1'],out['2'],c3,c4,"spaces",{k:sp[k] for k in ['Der','LieDer','LieTripleDer','SingJordanDer','S_LT','S_Lie','LT_all_standard','Lie_all_standard']})
            rows.append(rec)
    print("# cond2 records:",len(rows))
    # summarize interesting
    interesting=[r for r in rows if (r['any_AD'] and r['all_false_1_4']) or (r['i'] and r['ii'] and r['all_false_1_4'])]
    print("# interesting (AD or i,ii AND all 1-4 false):",len(interesting))
    for r in interesting[:20]:
        sp=r.get('spaces',{})
        print(" ",r['poset'],"S",r['S'],"dims",r['peirce'],"A-D",r['A'],r['B'],r['C'],r['D'],
              "1-4",r['cent']['e'],r['cent']['f'],r['3'],r['4'],
              "Der/Lie/LT/SLT/SLie",sp.get('Der'),sp.get('LieDer'),sp.get('LieTripleDer'),sp.get('S_LT'),sp.get('S_Lie'),
              "std",sp.get('LT_all_standard'),sp.get('Lie_all_standard'))
    # also any with spaces nonstandard
    nonstd=[r for r in rows if r.get('spaces') and (not r['spaces']['LT_all_standard'] or not r['spaces']['Lie_all_standard'])]
    print("# nonstandard records among computed:",len(nonstd))
    for r in nonstd[:20]:
        sp=r['spaces']; print(" NS",r['poset'],"S",r['S'],"A-D",r['A'],r['B'],r['C'],r['D'],"1-4",r['cent'],r['3'],r['4'],"dims",{k:sp[k] for k in ['Der','LieDer','LieTripleDer','SingJordanDer','S_LT','S_Lie','LT_all_standard','Lie_all_standard']})
    return rows

if __name__=='__main__':
    p=int(sys.argv[1]) if len(sys.argv)>1 else 3
    n=int(sys.argv[2]) if len(sys.argv)>2 else 4
    rows=main(p,n,do_spaces_for_all=(len(sys.argv)>3 and sys.argv[3]=='all'))
