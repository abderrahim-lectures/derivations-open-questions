"""Exact filtered split-local CNF search over F_2 for strictly nonunital B.

B has dim n, basis e_0..e_{n-1} with a degree map deg[i] (1..K) encoding a
splitting of the filtration B^k = F^? products: deg(e_i) >= k.  Structure
constants c(i,j,k) exist only when deg[k] >= deg[i]+deg[j]; otherwise the
product coordinate is constant 0.  We ask for an F_2-linear functional phi
and an associative multiplication with:
  (1) phi(a)=0 for all a in B with a^2=0 (checked for all a in F_2^n:
      phi(a)=1 => a^2 != 0);
  (2) some pair i<j has phi([e_i,e_j]) != 0;
  (3) optionally (strict=1): no e in B is a two-sided identity of B.
The script returns SAT/UNSAT and, on SAT, saves the model table and phi.
"""
import sys, time, json, itertools, argparse
from collections import Counter

class Builder:
    def __init__(self):
        self.nv = 0
        self.clauses = []
        self.and_cache = {}
    def newvar(self):
        self.nv += 1
        return self.nv
    def add(self, cl):
        self.clauses.append(list(cl))
    def AND(self, x, y):
        if x == y: return x
        key = (x, y) if x < y else (y, x)
        if key in self.and_cache: return self.and_cache[key]
        z = self.newvar()
        self.add([-z, x]); self.add([-z, y]); self.add([z, -x, -y])
        self.and_cache[key] = z
        return z
    def xor2(self, x, y):
        z = self.newvar()
        self.add([x, y, -z]); self.add([-x, -y, -z])
        self.add([x, -y, z]); self.add([-x, y, z])
        return z
    def xor_var(self, lits):
        cnt = Counter(lits)
        L = sorted(v for v, c in cnt.items() if c % 2 == 1)
        if len(L) == 0: return None
        acc = L[0]
        for i in range(1, len(L)):
            acc = self.xor2(acc, L[i])
        return acc
    def add_xor(self, lits, rhs):
        cnt = Counter(lits)
        L = sorted(v for v, c in cnt.items() if c % 2 == 1)
        if len(L) == 0:
            if rhs: self.add([])
            return
        if len(L) == 1:
            self.add([L[0]] if rhs else [-L[0]])
            return
        acc = L[0]
        for i in range(1, len(L) - 1):
            acc = self.xor2(acc, L[i])
        a, b = acc, L[-1]
        if rhs:
            self.add([a, b]); self.add([-a, -b])
        else:
            self.add([-a, b]); self.add([a, -b])

def build(deg, strict=True, verbose=True):
    n = len(deg)
    maxdeg = max(deg)
    # structure constants variables
    idx = {}; nv = 0
    for i in range(n):
        for j in range(n):
            s = deg[i] + deg[j]
            for k in range(n):
                if deg[k] >= s and k >= 0:
                    nv += 1; idx[(i,j,k)] = nv
    B = Builder(); B.nv = nv
    # phi variables on B
    phi = [B.newvar() for _ in range(n)]
    def pc(i,j,k):
        # returns ('const',0/1) or ('var',varid)
        if deg[k] < deg[i] + deg[j]:
            return (True, 0)
        return (False, idx[(i,j,k)])
    def term(a,b):
        ca,va = a; cb,vb = b
        if ca and cb: return ('const', int(va and vb))
        if ca: return ('const',0) if not va else b
        if cb: return ('const',0) if not vb else a
        return ('var', B.AND(va,vb))
    def collect(ts):
        c = 0; lits = []
        for kind,val in ts:
            if kind == 'const': c ^= val
            else: lits.append(val)
        return lits, c
    # associativity for i,j,l in 0..n-1, out 0..n-1
    neq = 0
    for i in range(n):
        for j in range(n):
            for l in range(n):
                for out in range(n):
                    L = []; R = []
                    for t in range(n):
                        L.append(term(pc(i,j,t), pc(t,l,out)))
                        R.append(term(pc(j,l,t), pc(i,t,out)))
                    lL,cL = collect(L); lR,cR = collect(R)
                    B.add_xor(lL + lR, cL ^ cR)
                    neq += 1
    if verbose: print(f'  assoc eq {neq} vars {B.nv} clauses {len(B.clauses)}', flush=True)
    # condition: for every a in F2^n with phi(a)=1 -> a^2 != 0
    for a in itertools.product([0,1], repeat=n):
        phivars = [phi[i] for i in range(n) if a[i]]
        pv = B.xor_var(phivars)
        if pv is None: continue  # phi(a) always 0
        sq_lits = []; sq_auto = False
        for out in range(n):
            ts = []
            for i in range(n):
                if not a[i]: continue
                for j in range(n):
                    if not a[j]: continue
                    ts.append(term(pc(i,j,out), ('const',1)))
            lits, c0 = collect(ts)
            if not lits:
                if c0: sq_auto = True; break
            else:
                v = B.xor_var(lits)
                # coordinate = XOR(lits) XOR c0; nonzero literal is v if c0=0 else -v
                sq_lits.append(-v if c0 else v)
        if sq_auto: continue
        if not sq_lits:
            B.add([-pv])
        else:
            B.add([-pv] + sq_lits)
    if verbose: print(f'  condition vars {B.nv} clauses {len(B.clauses)}', flush=True)
    # commutator condition exists i<j with phi([ei,ej]) != 0
    comm_vars = []
    for i in range(n):
        for j in range(i+1, n):
            ts = []
            for k in range(n):
                c1 = idx.get((i,j,k)); c2 = idx.get((j,i,k))
                if c1 is None and c2 is None: continue
                if c1 is not None and c2 is not None: diff = B.xor2(c1,c2)
                else: diff = c1 if c1 is not None else c2
                ts.append(B.AND(diff, phi[k]))
            if not ts: continue
            pv = B.xor_var(ts)
            if pv is not None: comm_vars.append(pv)
    if comm_vars: B.add(comm_vars)
    else: B.add([])
    if verbose: print(f'  comm vars {B.nv} clauses {len(B.clauses)}', flush=True)
    # strictness: no two-sided identity e in B
    if strict:
        nid = 0
        for e in itertools.product([0,1], repeat=n):
            clause = []; auto_fail = False
            for i in range(n):
                for side in (0,1):
                    for k in range(n):
                        delta = 1 if i == k else 0
                        terms = []
                        for j in range(n):
                            if not e[j]: continue
                            if side == 0: terms.append(pc(j,i,k))
                            else: terms.append(pc(i,j,k))
                        # terms are pc tuples: (True,0)=constant 0 or (False,var)
                        lits = [val for kind,val in terms if not kind]
                        c0 = 0
                        for kind,val in terms:
                            if kind and val: c0 ^= 1
                        v = B.xor_var(lits)
                        if v is None:
                            if (c0 ^ delta) == 1:
                                auto_fail = True; break
                        else:
                            # failure: value != delta, i.e. v = 1^delta^c0
                            want = 1 ^ delta ^ c0
                            clause.append(v if want else -v)
                    if auto_fail: break
                if auto_fail: break
            if auto_fail: continue
            if not clause:
                B.add([])
            else:
                B.add(clause)
            nid += 1
        if verbose: print(f'  strict ids {nid} vars {B.nv} clauses {len(B.clauses)}', flush=True)
    return B, idx, phi

def solve(deg, strict=True, solver='kissat404', verbose=True):
    from pysat.solvers import Solver
    t0 = time.time()
    B, idx, phi = build(deg, strict=strict, verbose=verbose)
    with Solver(name=solver, bootstrap_with=B.clauses) as S:
        res = S.solve(); model = S.get_model() if res else None
    dt = time.time() - t0
    if verbose: print(f'  result {"SAT" if res else "UNSAT"} time {dt:.2f}s', flush=True)
    if not res: return False, None, None, dt, B
    truth = {abs(x): (x > 0) for x in model}
    n = len(deg)
    tab = [[[0]*n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if deg[k] < deg[i] + deg[j]: tab[i][j][k] = 0
                else: tab[i][j][k] = 1 if truth[idx[(i,j,k)]] else 0
    ph = [1 if truth[phi[i]] else 0 for i in range(n)]
    return True, tab, ph, dt, B

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('profile', help='comma-separated layer dims, e.g. 2,1,1,1')
    ap.add_argument('--no-strict', action='store_true')
    ap.add_argument('--solver', default='kissat404')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    # deg map: layer 1 repeated d1 times, layer 2 repeated d2 times, ...
    deg = []
    for d, cnt in enumerate(map(int, args.profile.split(',')), start=1):
        deg.extend([d]*cnt)
    print('profile', args.profile, 'deg', deg, 'n', len(deg), flush=True)
    sat, tab, ph, dt, B = solve(deg, strict=not args.no_strict, solver=args.solver)
    out = args.out
    if sat and out:
        json.dump({'profile': args.profile, 'deg': deg, 'table': tab, 'phi': ph}, open(out,'w'))
        print('saved', out, flush=True)
