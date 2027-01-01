"""Run all positive-Peirce CNF checks for unital dim 7 with character (ker chi dim6)."""
import json, os, sys, time
from pysat.solvers import Solver
import peirce_strict_f2 as P2
import peirce_strict_f3 as P3

def cases():
    res=[]
    for b in range(1,5):
        for c in range(1,5):
            for m in range(1,5):
                for n in range(1,5):
                    if b+c+m+n==7: res.append((b,c,m,n))
    return res

def run():
    allcases=cases()
    assert len(allcases)==20
    structural_f3={(1,4,1,1),(4,1,1,1)}
    solvers=['kissat404','cadical195']
    out={'positive_quadruples':[list(x) for x in allcases],
         'structural_exclusions_f3':[list(x) for x in sorted(structural_f3)],
         'runs':[]}
    lines=[f"Positive Peirce quadruples (b,c,m,n), b+c+m+n=7: {len(allcases)} ordered cases",
           f"F_3 structural exclusions (opposite pair): {sorted(structural_f3)}"]
    for p,mod,skip in [(2,P2,set()),(3,P3,structural_f3)]:
        for (b,c,m,n) in allcases:
            if (b,c,m,n) in skip:
                continue
            t0=time.time()
            built=mod.build(b,c,m,n,strict=True,verbose=False)
            build_t=time.time()-t0
            if p==2:
                Bld,blocks,idx,phi=built; nvars=Bld.nv; clauses=Bld.clauses
            else:
                F,blocks,C,phi=built; nvars=F.B.nv; clauses=F.B.clauses
            rec={'p':p,'quad':[b,c,m,n],'vars':nvars,'clauses':len(clauses),
                 'build_seconds':round(build_t,4),'solver_results':{}}
            for sol in solvers:
                t=time.time()
                with Solver(name=sol,bootstrap_with=clauses) as S:
                    res=S.solve()
                dt=time.time()-t
                rec['solver_results'][sol]={'sat':bool(res),'seconds':round(dt,4)}
                assert not res, (p,b,c,m,n,sol,'SAT')
            out['runs'].append(rec)
            lines.append(f"p={p} quad={[b,c,m,n]} vars={nvars} clauses={len(clauses)} "+
                ' '.join(f"{s}={'SAT' if r['sat'] else 'UNSAT'}({r['seconds']}s)" for s,r in rec['solver_results'].items()))
    os.makedirs('results',exist_ok=True)
    json.dump(out,open('results/bd41-part3-peirce-output.json','w'),indent=1)
    lines.append('ALL PEIRCE CHECKS UNSAT (plus F_3 structural pair)')
    txt='\n'.join(lines)+'\n'
    open('results/bd41-part3-peirce-output.txt','w').write(txt)
    print(txt,end='')

if __name__=='__main__': run()
