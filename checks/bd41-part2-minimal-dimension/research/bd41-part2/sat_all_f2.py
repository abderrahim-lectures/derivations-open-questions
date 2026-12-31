#!/usr/bin/env python3
"""
SAT-based exhaustive search.

For dimension m over F_p (p=2 implemented bit-level; general p via bit-blasting
of F_p arithmetic), decide whether there exists an associative F_p-algebra A of
dimension m and an F_p-linear functional phi on A with

      phi(s) = 0  for all s in A with s^2 = 0,      and     phi(xy-yx) != 0  for some x,y.

Normalisation: phi != 0 (forced by phi([x,y]) != 0), so choose a basis
e_1,...,e_m with phi = e_1^* (dual coordinate).  Then the condition is

   (cond)  for every a in A with a_1 = 1:   a^2 != 0,
   (comm)  exists i<j:  [e_i,e_j] has nonzero e_1-coordinate.

For p=2: structure constants c^k_ij in F_2, c^k_ij = coefficient of e_k in e_i e_j.
"""
from collections import Counter
import itertools, sys, time

class Builder:
    def __init__(self):
        self.nv = 0
        self.clauses = []
        self.and_cache = {}
    def newvar(self):
        self.nv += 1
        return self.nv
    def add(self, cl):
        self.clauses.append(cl)
    def AND(self, x, y):
        if x == y: return x
        key = (x, y) if x < y else (y, x)
        if key in self.and_cache: return self.and_cache[key]
        z = self.newvar()
        self.add([-z, x]); self.add([-z, y]); self.add([z, -x, -y])
        self.and_cache[key] = z
        return z
    def xor2(self, x, y):
        """fresh z with z = x xor y (x,y positive var ids)"""
        z = self.newvar()
        self.add([x, y, -z]); self.add([-x, -y, -z]); self.add([x, -y, z]); self.add([-x, y, z])
        return z
    def xor_var(self, lits):
        """returns var/None with value = XOR(lits) mod 2; None means constant 0"""
        cnt = Counter(lits)
        L = sorted(v for v, c in cnt.items() if c % 2 == 1)
        if len(L) == 0: return None
        acc = L[0]
        for i in range(1, len(L)):
            acc = self.xor2(acc, L[i])
        return acc
    def add_xor(self, lits, rhs):
        """assert XOR(lits) = rhs"""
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
        if rhs:   # a xor b = 1
            self.add([a, b]); self.add([-a, -b])
        else:     # a xor b = 0
            self.add([-a, b]); self.add([a, -b])

def cvar(m, i, j, k):
    """1-based variable id for structure constant c^k_ij over F_2"""
    return 1 + i*m*m + j*m + k

def build_f2(m, require_unit=False, verbose=True):
    B = Builder()
    B.nv = m*m*m  # reserve structure-constant variables 1..m^3
    def c(i,j,k): return cvar(m,i,j,k)
    # ---- associativity: (e_i e_j) e_k = e_i (e_j e_k)
    assoc_count = 0
    for i in range(m):
        for j in range(m):
            for k in range(m):
                for a in range(m):
                    lhs = [B.AND(c(i,j,b), c(b,k,a)) for b in range(m)]
                    rhs = [B.AND(c(j,k,b), c(i,b,a)) for b in range(m)]
                    B.add_xor(lhs + rhs, 0)
                    assoc_count += 1
    if verbose: print(f"  associativity equations: {assoc_count}, vars now {B.nv}", flush=True)
    # ---- condition (cond)
    nv_pts = 0
    for v in itertools.product([0,1], repeat=m-1):
        a = (1,) + v
        ds = []
        for k in range(m):
            terms = [c(i,j,k) for i in range(m) for j in range(m) if a[i] and a[j]]
            d = B.xor_var(terms)
            ds.append(d)
        ds = [d for d in ds if d is not None]
        if len(ds) == 0:
            B.add([])
        else:
            B.add(ds)
        nv_pts += 1
    if verbose: print(f"  condition points: {nv_pts}, vars now {B.nv}, clauses {len(B.clauses)}", flush=True)
    # ---- commutator condition
    zs = []
    for i in range(m):
        for j in range(i+1, m):
            z = B.xor2(c(i,j,0), c(j,i,0))
            zs.append(z)
    B.add(zs)
    # ---- unit existence (optional)
    if require_unit:
        u = [B.newvar() for _ in range(m)]   # u_j = coefficient of e_j in unit u
        # u e_i = e_i and e_i u = e_i for all i
        for i in range(m):
            for k in range(m):
                # coord k of u*e_i = XOR_j (u_j AND c^k_{j i}) , must equal delta_{i,k}
                B.add_xor([B.AND(u[j], c(j,i,k)) for j in range(m)], 1 if i==k else 0)
                B.add_xor([B.AND(u[j], c(i,j,k)) for j in range(m)], 1 if i==k else 0)
    if verbose: print(f"  total: vars {B.nv}, clauses {len(B.clauses)}", flush=True)
    return B

def solve(m, name='cadical153', require_unit=False, verbose=True):
    from pysat.solvers import Solver
    B = build_f2(m, require_unit=require_unit, verbose=verbose)
    t0 = time.time()
    with Solver(name=name, bootstrap_with=B.clauses) as S:
        res = S.solve()
        model = S.get_model() if res else None
    if verbose: print(f"  m={m} solver={name} result={'SAT' if res else 'UNSAT'} time={time.time()-t0:.1f}s", flush=True)
    return res, model, B

if __name__ == '__main__':
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    name = sys.argv[2] if len(sys.argv) > 2 else 'cadical153'
    res, model, B = solve(m, name=name)
