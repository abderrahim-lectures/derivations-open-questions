"""Exact filtered split-local CNF search over F_3 for strictly nonunital B.

Same setup as filtered_strict_f2.py.  Structure constants and phi are ternary
(bit pairs, state 3 forbidden).  Condition: for every a in B, a^2=0 => phi(a)=0,
checked on projective representatives (first nonzero coordinate 1); since
lambda^2=1 for lambda=+-1 in F_3, a^2 is unchanged and phi(lambda a)=lambda phi(a).
On SAT saves the exact table and phi.
"""
import sys, time, json, itertools, argparse
from pysat.solvers import Solver

class B:
    def __init__(self, start=0):
        self.nv = start; self.clauses = []
    def newvar(self):
        self.nv += 1; return self.nv
    def add(self, cl): self.clauses.append(list(cl))
    def ternary_var(self):
        a = self.newvar(); b = self.newvar()
        self.add([-a, -b])  # forbid 11
        return (a, b)

def isconst(x): return isinstance(x, bool)

class F3:
    def __init__(self):
        self.B = B()
    def const(self, s):
        s %= 3
        return (bool(s & 1), bool((s >> 1) & 1))
    def neg(self, x):
        return (x[1], x[0])
    def scale(self, c, x):
        c %= 3
        if c == 0: return self.const(0)
        if c == 1: return x
        return self.neg(x)
    def gate_from_table(self, x, y, table):
        # trivial cases handled by callers; if x or y const, still works
        z0 = self.B.newvar(); z1 = self.B.newvar()
        self.B.add([-z0, -z1])
        out = (z0, z1)
        for s in range(3):
            for t in range(3):
                r = table[(s, t)] % 3
                conds = []
                ok = True
                for bit, sval in ((x[0], s & 1), (x[1], (s >> 1) & 1)):
                    if isconst(bit):
                        if bool(bit) != bool(sval): ok = False; break
                    else:
                        conds.append(bit if sval else -bit)
                if not ok: continue
                for bit, tval in ((y[0], t & 1), (y[1], (t >> 1) & 1)):
                    if isconst(bit):
                        if bool(bit) != bool(tval): ok = False; break
                    else:
                        conds.append(bit if tval else -bit)
                if not ok: continue
                for j in range(2):
                    rj = (r >> j) & 1
                    lit = out[j] if rj else -out[j]
                    if conds:
                        self.B.add([-c for c in conds] + [lit])
                    else:
                        # no conditions -> force output bit (should not happen if z1,z0 vars)
                        self.B.add([lit])
        return out
    def add(self, x, y):
        cx = isconst(x[0]) and isconst(x[1])
        cy = isconst(y[0]) and isconst(y[1])
        if cx and cy:
            sx = int(x[0]) + 2*int(x[1]); sy = int(y[0]) + 2*int(y[1])
            return self.const(sx + sy)
        if cx:
            sx = int(x[0]) + 2*int(x[1])
            if sx == 0: return y
        if cy:
            sy = int(y[0]) + 2*int(y[1])
            if sy == 0: return x
        table = {(s, t): (s + t) % 3 for s in range(3) for t in range(3)}
        return self.gate_from_table(x, y, table)
    def mul(self, x, y):
        if isconst(x[0]) and isconst(x[1]):
            sx = int(x[0]) + 2*int(x[1])
            return self.scale(sx, y)
        if isconst(y[0]) and isconst(y[1]):
            sy = int(y[0]) + 2*int(y[1])
            return self.scale(sy, x)
        table = {(s, t): (s * t) % 3 for s in range(3) for t in range(3)}
        return self.gate_from_table(x, y, table)
    def force_zero(self, x):
        for bit in x:
            if isconst(bit):
                if bit: self.B.add([])
            else:
                self.B.add([-bit])
    def nonzero_lits(self, x):
        """Return (automatic_nonzero, list of literals) for x != 0."""
        lits = []
        for bit in x:
            if isconst(bit):
                if bit: return True, []
            else:
                lits.append(bit)
        return False, lits
    def zero_clause_lits(self, x):
        """literals that imply x==0? For P=0 need conjunction -b0 and -b1;
        return (is_always_zero, list of lits for P!=0)."""
        pass

def build(deg, strict=True, verbose=True):
    n = len(deg)
    F = F3()
    C = {}
    for i in range(n):
        for j in range(n):
            s = deg[i] + deg[j]
            for k in range(n):
                if deg[k] >= s:
                    C[(i, j, k)] = F.B.ternary_var()
    phi = [F.B.ternary_var() for _ in range(n)]
    def pc(i, j, k):
        if deg[k] < deg[i] + deg[j]:
            return F.const(0)
        return C[(i, j, k)]
    def sum_list(lst):
        if not lst: return F.const(0)
        acc = lst[0]
        for t in lst[1:]:
            acc = F.add(acc, t)
        return acc
    # associativity
    neq = 0
    for i in range(n):
        for j in range(n):
            for l in range(n):
                for out in range(n):
                    L = []; R = []
                    for t in range(n):
                        a = pc(i, j, t); b = pc(t, l, out)
                        if not (a == F.const(0) or b == F.const(0)):
                            L.append(F.mul(a, b))
                        c = pc(j, l, t); d = pc(i, t, out)
                        if not (c == F.const(0) or d == F.const(0)):
                            R.append(F.mul(c, d))
                    if L or R:
                        diff = F.add(sum_list(L), F.neg(sum_list(R)))
                        F.force_zero(diff)
                    neq += 1
    if verbose: print(f'  assoc eq {neq} vars {F.B.nv} clauses {len(F.B.clauses)}', flush=True)
    # condition on projective reps: a^2=0 => phi(a)=0
    # clause (phi(a) bit0=0 OR a^2!=0) and (bit1=0 OR a^2!=0)
    pts = 0
    for a in itertools.product(range(3), repeat=n):
        # choose representative: first nonzero coordinate is 1 (skip 0 and first nonzero 2)
        first = None
        for x in a:
            if x: first = x; break
        if first is None or first == 2: continue
        # P = sum a_i phi_i
        terms = [F.scale(a[i], phi[i]) for i in range(n) if a[i]]
        P = sum_list(terms)
        p0, p1 = P
        # if P is identically 0 -> condition true
        if isconst(p0) and isconst(p1) and not p0 and not p1: continue
        # build sq expression coordinates
        sq_bits = []; sq_auto = False
        for out in range(n):
            terms2 = []
            for i in range(n):
                ai = a[i]
                if ai == 0: continue
                for j in range(n):
                    aj = a[j]
                    if aj == 0: continue
                    prod = pc(i, j, out)
                    if prod == F.const(0): continue
                    terms2.append(F.scale(ai*aj, prod))
            if not terms2:
                continue
            val = sum_list(terms2)
            aut, lits = F.nonzero_lits(val)
            if aut: sq_auto = True; break
            sq_bits.extend(lits)
        if sq_auto: continue
        # add clauses for each bit of P being 0
        for bit in (p0, p1):
            # literal for bit==0: -bit if var; if const True -> unsatisfiable unless sq; if const False -> no constraint
            if isconst(bit):
                if not bit: continue  # bit is 0 always, constraint holds
                # bit is 1 always -> require sq nonzero
                if not sq_bits: F.B.add([])
                else: F.B.add(sq_bits)
            else:
                if not sq_bits: F.B.add([-bit])
                else: F.B.add([-bit] + sq_bits)
        pts += 1
    if verbose: print(f'  condition pts {pts} vars {F.B.nv} clauses {len(F.B.clauses)}', flush=True)
    # commutator condition: exists pair i<j with phi([ei,ej]) != 0
    comm_bits = []; comm_auto = False
    for i in range(n):
        for j in range(i+1, n):
            terms = []
            for k in range(n):
                c1 = C.get((i, j, k)); c2 = C.get((j, i, k))
                if c1 is None and c2 is None: continue
                if c1 is not None and c2 is not None:
                    diff = F.add(c1, F.neg(c2))
                elif c1 is not None: diff = c1
                else: diff = F.neg(c2)
                if diff == F.const(0): continue
                terms.append(F.mul(diff, phi[k]))
            if not terms: continue
            val = sum_list(terms)
            aut, lits = F.nonzero_lits(val)
            if aut: comm_auto = True; break
            comm_bits.extend(lits)
        if comm_auto: break
    if not comm_auto:
        if not comm_bits: F.B.add([])
        else: F.B.add(comm_bits)
    if verbose: print(f'  comm vars {F.B.nv} clauses {len(F.B.clauses)}', flush=True)
    # strictness: no two-sided identity e in B.  In nilpotent filtered algebra
    # this is automatic, but encode honestly when requested.
    if strict:
        nid = 0
        for e in itertools.product(range(3), repeat=n):
            clause = []; auto_fail = False
            for i in range(n):
                for side in (0, 1):
                    for k in range(n):
                        delta = 1 if i == k else 0
                        terms = []
                        for j in range(n):
                            if e[j] == 0: continue
                            prod = pc(j, i, k) if side == 0 else pc(i, j, k)
                            if prod == F.const(0): continue
                            terms.append(F.scale(e[j], prod))
                        val = sum_list(terms) if terms else F.const(0)
                        diff = F.add(val, F.neg(F.const(delta)))
                        aut, lits = F.nonzero_lits(diff)
                        if aut:
                            auto_fail = True; break
                        clause.extend(lits)
                    if auto_fail: break
                if auto_fail: break
            if auto_fail: continue
            if not clause: F.B.add([])
            else: F.B.add(clause)
            nid += 1
        if verbose: print(f'  strict ids {nid} vars {F.B.nv} clauses {len(F.B.clauses)}', flush=True)
    return F, C, phi

def solve(deg, strict=True, solver='kissat404', verbose=True):
    t0 = time.time()
    F, C, phi = build(deg, strict=strict, verbose=verbose)
    tbuild = time.time() - t0
    with Solver(name=solver, bootstrap_with=F.B.clauses) as S:
        res = S.solve(); model = S.get_model() if res else None
    dt = time.time() - t0
    if verbose: print(f'  built {tbuild:.2f}s result {"SAT" if res else "UNSAT"} time {dt:.2f}s', flush=True)
    if not res: return False, None, None, dt, F
    truth = {abs(x): (x > 0) for x in model}
    def bitval(x):
        if isconst(x): return int(x)
        return 1 if truth[x] else 0
    def tval(x):
        return bitval(x[0]) + 2*bitval(x[1])
    n = len(deg)
    tab = [[[0]*n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if deg[k] < deg[i] + deg[j]: tab[i][j][k] = 0
                else: tab[i][j][k] = tval(C[(i, j, k)])
    ph = [tval(phi[i]) for i in range(n)]
    return True, tab, ph, dt, F

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('profile', help='comma-separated layer dims, e.g. 2,1,1,1')
    ap.add_argument('--no-strict', action='store_true')
    ap.add_argument('--solver', default='kissat404')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    deg = []
    for d, cnt in enumerate(map(int, args.profile.split(',')), start=1):
        deg.extend([d]*cnt)
    print('profile', args.profile, 'deg', deg, 'n', len(deg), flush=True)
    sat, tab, ph, dt, F = solve(deg, strict=not args.no_strict, solver=args.solver)
    if sat and args.out:
        json.dump({'profile': args.profile, 'deg': deg, 'table': tab, 'phi': ph}, open(args.out, 'w'))
        print('saved', args.out, flush=True)
