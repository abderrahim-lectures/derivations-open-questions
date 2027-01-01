#!/usr/bin/env python3
"""
Exact verifier for all residual size-7 supports of BD-14 part 3.

The C++ scanner `scan7.cpp` exhausts every disconnected 7-support that can be
translated to contain 01234 in a pair component of size <= 3 (every
disconnected 7-support has such a component), filters the proved part-1/2
criteria, and outputs the 76 survivors.  This script independently:
  * checks the 76 survivors form exactly 14 orbits under S5 x reversal;
  * rebuilds the pair components and forced singleton-fibre equations;
  * handles orbit 0 by the zero coordinate in the forced C-line;
  * verifies the 13 sparse matrix-unit path witnesses over Z[rho] and the
    resulting nonproportional-g test for arbitrary nonzero D coefficients.
"""
import collections
import itertools
import json
import pathlib
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

HERE = pathlib.Path(__file__).resolve().parent
ROOT = next(parent for parent in HERE.parents if (parent / 'research/bd14/templates_m3_d5.tsv').is_file())

# ---------- pair graph ----------
def invd(s):
    out = [None] * 5
    for i, x in enumerate(s):
        out[int(x)] = str(i)
    return "".join(out)

def rel(p, q):
    ip = invd(p)
    return "".join(ip[int(ch)] for ch in q)

cert = json.loads((HERE / "certificate_size7.json").read_text())
deltas = set()
for line in (ROOT / cert["template_file"]).read_text().splitlines()[1:]:
    if line.strip():
        d = line.split("\t")[0]
        deltas.add(d)
        deltas.add(invd(d))
assert len(deltas) == 42

def adjacent(a, b):
    return rel(a, b) in deltas

def components(S):
    unseen = set(S)
    out = []
    while unseen:
        root = sorted(unseen)[0]
        unseen.remove(root)
        comp = [root]
        stack = [root]
        while stack:
            u = stack.pop()
            for v in list(unseen):
                if adjacent(u, v):
                    unseen.remove(v)
                    comp.append(v)
                    stack.append(v)
        out.append(sorted(comp))
    return sorted(out, key=lambda c: (-len(c), c))

# ---------- check scan output / orbit coverage ----------
scan_lines = [l for l in (HERE / "scan7_exact.out").read_text().splitlines() if l.strip()]
assert scan_lines[0] == "checked 547812364 residual 76", scan_lines[0]
survivors = [tuple(sorted(l.split())) for l in scan_lines[1:]]
assert len(survivors) == 76 and len(set(survivors)) == 76

PERMS = list(itertools.permutations(range(5)))
def ap(w, p):
    return "".join(str(p[int(ch)]) for ch in w)

def canonical(S):
    best = None
    for p in PERMS:
        T = tuple(sorted(ap(w, p) for w in S))
        if best is None or T < best:
            best = T
        T2 = tuple(sorted(ap(w, p)[::-1] for w in S))
        if T2 < best:
            best = T2
    return best

orbit_map = {}
cert_reps = [tuple(sorted(o["support"])) for o in cert["orbits"]]
assert len(cert_reps) == 14
for i, S in enumerate(cert_reps):
    c = canonical(S)
    assert c not in orbit_map, (i, c)
    orbit_map[c] = i
counts = collections.Counter()
for S in survivors:
    c = canonical(S)
    assert c in orbit_map, f"uncovered survivor {S}"
    counts[orbit_map[c]] += 1
assert set(counts) == set(range(14))
assert sum(counts.values()) == 76
print("scan survivors:", len(survivors), "-> 14 S5 x reversal orbits; counts:", dict(sorted(counts.items())))

# ---------- equations and symbolic witnesses ----------
rho = sp.symbols("rho")
def E(a, b):
    return sp.Matrix(3, 3, lambda i, j: 1 if (i, j) == (a, b) else 0)

def eval_word(X, w):
    M = sp.eye(3)
    for ch in w:
        M = M * X[int(ch)]
    return sp.expand(M)

def nullspace_rows(rows, n):
    if not rows:
        return sp.eye(n).tolist()
    return [list(v) for v in sp.Matrix(rows).nullspace()]


def all_invariant_factors_one(rows, n):
    """True iff the integer row module is primitive (all Smith factors 1),
    so rank and the rational nullspace description remain valid in every
    characteristic."""
    if not rows:
        return True
    M = sp.Matrix(rows)
    S = smith_normal_form(M, domain=sp.ZZ)
    diag = [abs(int(S[i, i])) for i in range(min(S.rows, S.cols)) if S[i, i] != 0]
    return all(x == 1 for x in diag)

def primitive(v):
    den = 1
    for x in v:
        den = sp.ilcm(den, sp.denom(x))
    w = [int(sp.Integer(x * den)) for x in v]
    g = 0
    for x in w:
        g = sp.igcd(g, abs(x))
    w = [x // g for x in w]
    for x in w:
        if x:
            if x < 0:
                w = [-y for y in w]
            break
    return w

tvar, avar, lamC, lamD = sp.symbols("t a lambda_C lambda_D")
zeroed_total = 0
for o in cert["orbits"]:
    idx = o["orbit"]
    S = o["support"]
    comps = components(S)
    assert len(comps) == 2
    assert sorted(comps, key=lambda c: (-len(c), c)) == [
        sorted(o["components"]["larger"]), sorted(o["components"]["smaller"])]
    C, D = comps
    nC, nD = len(C), len(D)
    eqC, eqD = [], []
    for j in range(5):
        fib = collections.defaultdict(list)
        for w in S:
            fib[w.replace(str(j), "")].append(w)
        pure_single_C = any(len(ws) == 1 and ws[0] in C for ws in fib.values())
        pure_single_D = any(len(ws) == 1 and ws[0] in D for ws in fib.values())
        if pure_single_C:
            for ws in fib.values():
                vec = [1 if (w in ws and w in D) else 0 for w in D]
                if any(vec) and vec not in eqD:
                    eqD.append(vec)
        if pure_single_D:
            for ws in fib.values():
                vec = [1 if (w in ws and w in C) else 0 for w in C]
                if any(vec) and vec not in eqC:
                    eqC.append(vec)
    assert all_invariant_factors_one(eqC, nC) and all_invariant_factors_one(eqD, nD), idx
    nullC = nullspace_rows(eqC, nC)
    nullD = nullspace_rows(eqD, nD)
    assert len(nullC) == 1, (idx, len(nullC))
    Cbasis = primitive(nullC[0])
    if idx == 0:
        # Forced C-line has a zero entry, impossible for an exact support.
        assert nC == 5 and nD == 2 and len(nullD) == 1
        assert any(x == 0 for x in Cbasis), (idx, Cbasis)
        print(f"orbit  0: {nC}+{nD}, forced C-line {Cbasis} has a zero coordinate -> impossible on exact support")
        continue
    assert nC == 4 and nD == 3 and len(nullD) == 2, (idx, nC, nD, len(nullD))
    assert all(x != 0 for x in Cbasis), (idx, Cbasis)
    # D-space is the plane sum(a,b,c)=0, and every support coefficient is nonzero.
    assert all(sum(v) == 0 for v in nullD), (idx, nullD)

    w = o["witness"]
    assert w is not None
    edges = w["edges"]
    assert len(edges) == 5
    tar = w["parameter_variable"]
    X = []
    for i, (ur, uc, vr, vc) in enumerate(edges):
        M = sp.zeros(3, 3)
        M[vr, vc] += 1
        if (ur, uc) == (vr, vc):
            assert i != tar
        else:
            if i == tar:
                M[ur, uc] += rho
            else:
                M[ur, uc] += 1
        X.append(M)
    Um = sp.zeros(3, 3)
    for k, word in enumerate(C):
        Um += Cbasis[k] * eval_word(X, word)
    Um = sp.expand(Um)
    nzU = [(i, j, sp.expand(Um[i, j])) for i in range(3) for j in range(3) if sp.expand(Um[i, j]) != 0]
    assert len(nzU) == 1, (idx, nzU)
    us = w["usign"]
    assert nzU[0][:2] == tuple(w["E"]) and sp.expand(nzU[0][2] - us * rho) == 0, (idx, nzU)
    target_D = D[w["target_V_index"]]
    Wm = eval_word(X, target_D)
    nzW = [(i, j, sp.expand(Wm[i, j])) for i in range(3) for j in range(3) if sp.expand(Wm[i, j]) != 0]
    assert len(nzW) == 1, (idx, nzW)
    vs = w["vsign"]
    assert nzW[0][:2] == tuple(w["E"]) and sp.expand(nzW[0][2] - vs) == 0, (idx, nzW)
    target_U = C[w["target_U_index"]]
    for word in S:
        if word not in (target_U, target_D):
            assert eval_word(X, word) == sp.zeros(3, 3), (idx, word, eval_word(X, word))
            zeroed_total += 1
    # f(X)=t*us*rho*E + a*vs*E; choose rho=-a*vs/(t*us).
    rho_star = -(avar * vs) / (tvar * us)
    f_eval = sp.expand(tvar * us * rho_star + avar * vs)
    g_eval = sp.factor(lamC * tvar * us * rho_star + lamD * avar * vs)
    assert f_eval == 0
    assert sp.simplify(g_eval - (lamD - lamC) * avar * vs) == 0

print("all 14 forced equation matrices have unit Smith invariant factors (same rank in every characteristic)")
print("orbit 0: contradiction from forced zero coordinate")
print("orbits 1..13: C forced to a nonzero 1D line; D forced to the 2D plane a+b+c=0")
print("all 13 sparse witnesses verified over Z[rho]: U=usign*rho*E, target D=vsign*E")
print("non-target support words identically zero:", zeroed_total)
print("for any nonzero target D coefficient a and t, rho=-a*vsign/(t*usign) gives f=0, g=(lambda_D-lambda_C)*a*vsign*E")
print("ALL RESIDUAL SIZE-7 ORBITS CERTIFIED OVER EVERY FIELD (14 orbits, 76 translated survivors)")
