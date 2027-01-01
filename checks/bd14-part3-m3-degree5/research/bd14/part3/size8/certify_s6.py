#!/usr/bin/env python3
"""Exact all-field certificate for the 6,240 residual size-6 supports.

Strategy (carried out and verified here, integer/symbolic exact arithmetic):
For each of the 28 residual size-6 orbit representatives S:
  * pair graph components (from the 42 strong deltas) are a 4-set C4 and a 2-set C2;
  * every disconnected-contraction polynomial f supported on S belongs to
    L_cut = {f : D_jk f = 0 for all cross pairs of a bipartition A|B of {0..4}};
  * for every bipartition admitting a full-support vector in L_cut, we exhibit
    a basis p_k of L_cut cap P[S] with pairwise disjoint supports covering S,
    and a one-parameter evaluation template T(t) = T0 with x_j -> x_j + t*E
    such that all p_k(T(t)) are scalar multiples of one fixed matrix unit,
    with exactly one contributing basis vector in each pair-graph component,
    one constant and one nonconstant linear form, and nonzero determinant.
Then the degree-4 contraction/pair-component ratios must coincide over any field.
The 28 orbits under S5 relabeling x reversal cover exactly the 6,240 supports.
"""
import csv, itertools, json, sys, os
from collections import defaultdict
import sympy as sp

from pathlib import Path as _Path
REPO = str(next(parent for parent in _Path(__file__).resolve().parents if (parent / 'research/bd14/templates_m3_d5.tsv').is_file()))
WALL = os.path.join(REPO, 'research/bd14/part2/wall')
TEMPLATES = os.path.join(REPO, 'research/bd14/templates_m3_d5.tsv')

W5 = [''.join(p) for p in itertools.permutations('01234')]
IDX = {w: i for i, w in enumerate(W5)}

# ---------- part-1 42 delta set and pair graph ----------
rows = list(csv.DictReader(open(TEMPLATES), delimiter='\t'))
assert len(rows) == 38
base = {r['delta'] for r in rows}
def invstr(d):
    out = [0]*5
    for i,x in enumerate(d):
        out[int(x)] = i
    return ''.join(map(str, out))
A = {tuple(map(int, d)) for d in (base | {invstr(d) for d in base})}
assert len(A) == 42
def rel_perm(s, t):
    pos = {c:i for i,c in enumerate(s)}
    return tuple(pos[c] for c in t)
def pair_adj(s, t):
    return rel_perm(s, t) in A or rel_perm(t, s) in A
def components(S):
    n = len(S); par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i in range(n):
        for j in range(i+1, n):
            if pair_adj(S[i], S[j]):
                a, b = find(i), find(j)
                if a != b: par[a] = b
    out = defaultdict(list)
    for i in range(n): out[find(i)].append(i)
    return sorted(out.values(), key=lambda c: (len(c), c))

# ---------- double contractions and cut spaces ----------
def delete(w, syms):
    return ''.join(c for c in w if c not in syms)
_d2_cache = {}
def D2_rows(a, b):
    key = (tuple(sorted(a)), tuple(sorted(b)))
    if key in _d2_cache: return _d2_cache[key]
    rows = []
    for j in key[0]:
        for k in key[1]:
            rem = [c for c in '01234' if c not in (str(j), str(k))]
            for u in [''.join(p) for p in itertools.permutations(rem)]:
                row = [0]*120
                for i, w in enumerate(W5):
                    if delete(w, {str(j), str(k)}) == u:
                        row[i] = 1
                rows.append(row)
    _d2_cache[key] = rows
    return rows

CUTS = []
for mask in range(1, 31):
    aa = [i for i in range(5) if (mask >> i) & 1]
    bb = [i for i in range(5) if not ((mask >> i) & 1)]
    if 0 in aa and bb:
        CUTS.append((tuple(aa), tuple(bb)))
assert len(CUTS) == 15

def cut_nullspace_basis(S, a, b):
    cols = [IDX[w] for w in S]
    rr = D2_rows(a, b)
    sub = sp.Matrix([[row[c] for c in cols] for row in rr])
    ns = sub.nullspace()
    out = []
    for v in ns:
        l = 1
        for x in v: l = sp.ilcm(l, sp.denom(x))
        ints = [int(x*l) for x in v]
        g = 0
        for x in ints: g = sp.gcd(g, abs(x))
        ints = [int(x//g) for x in ints]
        # make first nonzero positive for canonical output
        first = next(x for x in ints if x)
        if first < 0: ints = [-x for x in ints]
        out.append(ints)
    return out

# ---------- matrix-unit arithmetic ----------
MUS = [(i, j) for i in range(3) for j in range(3)]
MU_INDEX = {mu: i for i, mu in enumerate(MUS)}
def mul_mu(a, b):
    (i,j),(k,l) = a,b
    return (i,l) if j == k else None
def eval_word_mu(Tmu, w):
    cur = None
    for ch in w:
        mu = Tmu[int(ch)]
        if cur is None: cur = mu
        else: cur = mul_mu(cur, mu)
        if cur is None: return None
    return cur
def eval_vec_mu(vec, S, Tmu):
    d = {}
    for i, w in enumerate(S):
        c = vec[i]
        if c == 0: continue
        mu = eval_word_mu(Tmu, w)
        if mu is not None:
            d[mu] = d.get(mu, 0) + c
    return {mu:c for mu,c in d.items() if c != 0}

def mat_mu(idx):
    p, q = MUS[idx]
    return sp.Matrix([[1 if (i,j) == (p,q) else 0 for j in range(3)] for i in range(3)])
def mat_mu_tuple(tup):
    return [mat_mu(t) for t in tup]

def eval_word_matrices(T, w):
    M = sp.eye(3)
    for ch in w:
        M = M * T[int(ch)]
    return M

def find_MU_base(S, vecs):
    """Find first matrix-unit tuple T0 such that all vecs evaluate to scalar
    multiples of one matrix unit (allow zero)."""
    for T in itertools.product(range(9), repeat=5):
        Tmu = [MUS[t] for t in T]
        common = None; ok = True
        evals = []
        for v in vecs:
            d = eval_vec_mu(v, S, Tmu)
            if len(d) > 1: ok = False; break
            if d:
                mu, c = next(iter(d.items()))
                if common is None: common = mu
                elif common != mu: ok = False; break
                evals.append((MU_INDEX[mu], c))
            else:
                evals.append((None, 0))
        if ok and common is not None:
            return T, evals, MU_INDEX[common]
    return None

def find_template(S, vecs, comp_of, c4, c2, T0):
    Tmu = [MUS[t] for t in T0]
    E0 = [eval_vec_mu(v, S, Tmu) for v in vecs]
    for j in range(5):
        for alt in range(9):
            if MUS[alt] == Tmu[j]: continue
            Talt = Tmu[:]; Talt[j] = MUS[alt]
            E1 = [eval_vec_mu(v, S, Talt) for v in vecs]
            ok = True; mu_common = None; lines = {}
            for k in range(len(vecs)):
                keys = set(E0[k]) | set(E1[k])
                if len(keys) > 1: ok = False; break
                if len(keys) == 1:
                    mu = next(iter(keys))
                    if mu_common is None: mu_common = mu
                    elif mu_common != mu: ok = False; break
                    ca = E0[k].get(mu, 0); cb = E1[k].get(mu, 0)
                    lines[k] = (ca, cb)
                else:
                    lines[k] = (0, 0)
            if not ok: continue
            nz4 = [k for k in range(len(vecs)) if comp_of[k] == c4 and lines[k] != (0,0)]
            nz2 = [k for k in range(len(vecs)) if comp_of[k] == c2 and lines[k] != (0,0)]
            if len(nz4) != 1 or len(nz2) != 1: continue
            k4, k2 = nz4[0], nz2[0]
            a4, b4 = lines[k4]; a2, b2 = lines[k2]
            det = a4*b2 - a2*b4
            if det == 0: continue
            if not ((b4 == 0 and b2 != 0) or (b2 == 0 and b4 != 0)): continue
            return (j, alt, MU_INDEX[mu_common], {kk:(int(vv[0]),int(vv[1])) for kk,vv in lines.items()}, (int(k4), int(k2)), int(det))
    return None

def symbolic_verify_record(S, vecs, T0, j, alt, mu_idx, lines, k4, k2, comp_of):
    """Independent exact symbolic check over Q[t] of the template claim."""
    t = sp.Symbol('t')
    T = mat_mu_tuple(T0)
    T[j] = T[j] + t * mat_mu(alt)
    Emu = sp.zeros(3,3); p,q = MUS[mu_idx]; Emu[p,q] = 1
    for k, v in enumerate(vecs):
        M = sp.zeros(3,3)
        for i, w in enumerate(S):
            if v[i] != 0: M += v[i] * eval_word_matrices(T, w)
        M = sp.expand(M)
        ca, cb = lines[k]
        expected = sp.expand((ca + cb*t) * Emu)
        if M != expected:
            return False, (k, M, expected)
    # check pattern
    a4,b4 = lines[k4]; a2,b2 = lines[k2]
    det = a4*b2 - a2*b4
    if det == 0: return False, 'det0'
    if not ((b4 == 0 and b2 != 0) or (b2 == 0 and b4 != 0)): return False, 'slopes'
    return True, None

def main():
    reps = [line.split() for line in open(os.path.join(WALL, 'orbit6_reps.txt')) if line.strip()]
    bad6 = {tuple(line.split()) for line in open(os.path.join(WALL, 'bad6.txt')) if line.strip()}
    assert len(reps) == 28 and len(bad6) == 6240

    all_ok = True
    records = []
    for ri, S in enumerate(reps):
        comps = components(S)
        sizes = sorted(len(c) for c in comps)
        assert sizes == [2,4], (ri, comps)
        c4 = next(k for k,c in enumerate(comps) if len(c) == 4)
        c2 = next(k for k,c in enumerate(comps) if len(c) == 2)
        # all cuts with full-support L_cut cap P[S]
        case_records = []
        base_cache = None
        for (a,b) in CUTS:
            vecs = cut_nullspace_basis(S, a, b)
            if not vecs: continue
            # full-support possible iff no coordinate is identically zero on nullspace
            if any(all(v[i] == 0 for v in vecs) for i in range(6)): continue
            # basis supports pairwise disjoint and covering S, each in one pair component
            supps = [set(i for i,x in enumerate(v) if x != 0) for v in vecs]
            assert all(supps[i].isdisjoint(supps[k]) for i in range(len(supps)) for k in range(i+1,len(supps)))
            assert set().union(*supps) == set(range(6))
            comp_of = []
            for supp in supps:
                cid = next((k for k,c in enumerate(comps) if supp <= set(c)), None)
                assert cid is not None, (ri, a, b, supp, comps)
                comp_of.append(cid)
            assert set(comp_of) == {c4, c2}
            if base_cache is None:
                # Use the first full-support cut to find a matrix-unit base T0.
                base_cache = find_MU_base(S, vecs)
                assert base_cache is not None, (ri, 'no MU base', a, b)
            T0 = base_cache[0]
            tmpl = find_template(S, vecs, comp_of, c4, c2, T0)
            if tmpl is None:
                # Try other MU bases if needed (deterministic search)
                found=False
                for T in itertools.product(range(9), repeat=5):
                    Tmu = [MUS[t] for t in T]
                    # quick accept if T gives scalar eval for all vecs
                    ok=True; common=None
                    for v in vecs:
                        d=eval_vec_mu(v,S,Tmu)
                        if len(d)>1: ok=False;break
                        if d:
                            mu=next(iter(d))
                            if common is None: common=mu
                            elif common!=mu: ok=False;break
                    if ok and common is not None:
                        t2=find_template(S,vecs,comp_of,c4,c2,T)
                        if t2 is not None:
                            T0=T; tmpl=t2; found=True; break
                assert found, (ri, a, b, 'no template')
            j, alt, mu_idx, lines, (k4,k2), det = tmpl
            ok, err = symbolic_verify_record(S, vecs, T0, j, alt, mu_idx, lines, k4, k2, comp_of)
            if not ok:
                print('SYMBOLIC FAIL', ri, a, b, err); all_ok = False
            case_records.append({
                'cut': [list(a), list(b)],
                'basis': [list(v) for v in vecs],
                'supports': [sorted(list(x)) for x in supps],
                'components': [int(x) for x in comp_of],
                'T0': list(T0),
                'perturb_variable': int(j),
                'add_matrix_unit': int(alt),
                'common_matrix_unit': MUS[mu_idx],
                'lines': {str(k): list(lines[k]) for k in range(len(vecs))},
                'contributing_indices': [int(k4), int(k2)],
                'determinant': int(det),
            })
        # orbit coverage under S5 relabeling x reversal
        orbit = set()
        for perm in itertools.permutations(range(5)):
            for rev in (False, True):
                simgs = []
                for w in S:
                    ww = ''.join(str(perm[int(c)]) for c in w)
                    if rev: ww = ww[::-1]
                    simgs.append(ww)
                orbit.add(tuple(sorted(simgs)))
        inbad = all(o in bad6 for o in orbit)
        records.append({
            'rep_index': ri,
            'support': S,
            'components': [list(c) for c in comps],
            'c4': int(c4), 'c2': int(c2),
            'cut_cases': case_records,
            'orbit_size': len(orbit),
            'orbit_in_bad6': inbad,
        })
        if not inbad:
            print('ORBIT NOT IN BAD6', ri); all_ok = False
    # verify orbits partition bad6 exactly
    union = set()
    for rec in records:
        S = rec['support']
        for perm in itertools.permutations(range(5)):
            for rev in (False, True):
                imgs=[]
                for w in S:
                    ww=''.join(str(perm[int(c)]) for c in w)
                    if rev: ww=ww[::-1]
                    imgs.append(ww)
                union.add(tuple(sorted(imgs)))
    print('orbit union size', len(union), 'bad6 size', len(bad6), 'equal', union == bad6)
    if union != bad6: all_ok = False
    total_cases = sum(len(r['cut_cases']) for r in records)
    print('representatives', len(records), 'total cut cases', total_cases)
    print('all templates symbolically verified:', all_ok)
    with open('s6_wall_certificate.json','w') as f:
        json.dump({'reps': records, 'orbit_union_equals_bad6': union == bad6}, f, indent=1)
    if not all_ok:
        sys.exit(1)
    print('=== ALL S6 WALL TEMPLATE CHECKS PASSED ===')

if __name__ == '__main__':
    main()
