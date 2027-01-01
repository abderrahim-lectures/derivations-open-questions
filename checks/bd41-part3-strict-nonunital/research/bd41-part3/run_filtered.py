"""Run all exhaustive filtered split-local CNF checks for dim J=6 over F_2,F_3."""
import json, os, sys, time, itertools
from pysat.solvers import Solver
import filtered_strict_f2 as F2
import filtered_strict_f3 as F3

def compositions(total, first=2, minlen=4):
    # all tuples summing to total with first entry first and length >= minlen
    res=[]
    def rec(rem, cur):
        if rem==0:
            if len(cur)>=minlen: res.append(tuple(cur))
            return
        for x in range(1,rem+1):
            rec(rem-x, cur+[x])
    rec(total-first,[first])
    return sorted(res)

def deg_from_profile(prof):
    deg=[]
    for d,cnt in enumerate(prof,start=1): deg.extend([d]*cnt)
    return deg

def run():
    profiles=compositions(6,2,4)
    expected=sorted([(2,1,1,2),(2,1,2,1),(2,2,1,1),(2,1,1,1,1)])
    assert profiles==expected, (profiles,expected)
    solvers=['kissat404','cadical195']
    out={'profiles_checked':[list(p) for p in profiles],
         'exhaustive_list_note':'compositions of 6 with first part 2 and length >= 4 (J^4 != 0)',
         'excluded_compositions':[list(p) for p in compositions(6,2,1) if p not in profiles],
         'runs':[]}
    lines=[f"Exhaustive local profiles (dim J=6, J/J^2=2, J^4!=0): {profiles}",
           f"Excluded profiles (J^4=0 imply J^2 square-zero): {out['excluded_compositions']}"]
    for p,mod in [(2,F2),(3,F3)]:
        for prof in profiles:
            deg=deg_from_profile(prof)
            t0=time.time()
            built=mod.build(deg,strict=True,verbose=False)
            build_t=time.time()-t0
            if p==2:
                B,idx,phi=built; nvars=B.nv; clauses=B.clauses
            else:
                F,C,phi=built; nvars=F.B.nv; clauses=F.B.clauses
            rec={'p':p,'profile':list(prof),'deg':deg,'vars':nvars,'clauses':len(clauses),
                 'build_seconds':round(build_t,4),'solver_results':{}}
            for sol in solvers:
                t=time.time()
                with Solver(name=sol,bootstrap_with=clauses) as S:
                    res=S.solve()
                dt=time.time()-t
                rec['solver_results'][sol]={'sat':bool(res),'seconds':round(dt,4)}
                assert not res, (p,prof,sol,'SAT')
            out['runs'].append(rec)
            lines.append(f"p={p} profile={list(prof)} vars={nvars} clauses={len(clauses)} "+
                ' '.join(f"{s}={'SAT' if r['sat'] else 'UNSAT'}({r['seconds']}s)" for s,r in rec['solver_results'].items()))
    os.makedirs('results',exist_ok=True)
    json.dump(out,open('results/bd41-part3-filtered-output.json','w'),indent=1)
    lines.append('ALL FILTERED CHECKS UNSAT')
    txt='\n'.join(lines)+'\n'
    open('results/bd41-part3-filtered-output.txt','w').write(txt)
    print(txt,end='')

if __name__=='__main__': run()
