#!/usr/bin/env python3
"""Independent exact verifier for the BD-14 part 4 size-9 theorem.

All arithmetic is exact (integer/rational/sympy integer Smith forms).
Checks:
1. Four residual scan files (c=1,2,3,4) have the expected exact counts and are
   residual under the three all-field filters (disconnected 42-delta pair
   graph; no injective D_j; disconnected singleton-fibre component-link graph).
2. The S_5 relabelling x word-reversal orbit census gives 670 orbits with the
   exact orbit-size distribution, and the c=1 residual orbits are exactly the
   C_9 kernel/pair class (2,280 supports, 11 orbits).
3. Every residual orbit rep outside C_9 has K cap P[S]=0 over every field
   (the 120 x 9 contraction matrix has Smith invariant factors all 1).
4. All 15 cut matrices on every residual rep have unit nonzero Smith invariant
   factors, so their ranks and nullspaces are identical over every field.
5. Every full-support-eligible cut has a primitive integer nullspace basis with
   unit Smith factors, component-supported vectors and private coordinates.
6. Every eligible (rep,cut) has a spanning-tree set of matrix-unit templates
   whose exact evaluations and sparse constant/slope conditions are checked;
   hence all pair-component ratios coincide over every field.
"""
import sys, os, json, itertools, time, hashlib
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, lcm
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as c

EXPECT = {
    'raw_counts': {1: 19, 2: 652, 3: 930, 4: 5156},
    'raw_total': 6757,
    'orbits': 670,
    'orbit_sizes': {240: 654, 120: 16},
    'residual_support_total': 158880,
    'C9_orbits': 11,
    'C9_supports': 2280,
    'outside_C9_orbits': 659,
    'outside_C9_supports': 156600,
    'eligible_cases': 752,
    'reps_with_eligible': 657,
    'template_edges': 911,
}

def load_lines(path):
    out = []
    with open(path) as f:
        for line in f:
            toks = line.strip().split()
            if not toks or toks[0] == 'checked':
                continue
            out.append(tuple(sorted(toks)))
    return out

def residual_filter(S):
    """True iff S passes the residual filters (disconnected pair graph,
    noninjective every D_j, disconnected singleton-link graph)."""
    ids = [c.IDX[w] for w in S]
    # pair graph components
    comps = c.pair_components(S)
    if len(comps) == 1:
        return False
    # injective D_j?
    for j in range(5):
        codes = [''.join(ch for ch in w if ch != str(j)) for w in S]
        if len(set(codes)) == len(S):
            return False
    # singleton-link graph on components
    nc = len(comps)
    cid = {i: k for k, comp in enumerate(comps) for i in comp}
    link = [[False]*nc for _ in range(nc)]
    for j in range(5):
        cnt = Counter(''.join(ch for ch in w if ch != str(j)) for w in S)
        seen = []
        for i, w in enumerate(S):
            code = ''.join(ch for ch in w if ch != str(j))
            if cnt[code] == 1:
                k = cid[i]
                if k not in seen:
                    seen.append(k)
        for a in range(len(seen)):
            for b in range(a+1, len(seen)):
                link[seen[a]][seen[b]] = link[seen[b]][seen[a]] = True
    vis = {0}; stack = [0]
    while stack:
        u = stack.pop()
        for v in range(nc):
            if link[u][v] and v not in vis:
                vis.add(v); stack.append(v)
    return len(vis) < nc

def canonical_orbit(S):
    best = None
    for perm in itertools.permutations(range(5)):
        T = c.relabel_words(S, perm)
        if best is None or T < best:
            best = T
        R = tuple(sorted(w[::-1] for w in T))
        if R < best:
            best = R
    return best

def orbit_images(S):
    out = set()
    for perm in itertools.permutations(range(5)):
        T = c.relabel_words(S, perm)
        out.add(T)
        out.add(tuple(sorted(w[::-1] for w in T)))
    return out

def snf_diag(M):
    Sm = smith_normal_form(M, domain=sp.ZZ)
    return [int(Sm[i, i]) for i in range(min(Sm.rows, Sm.cols))]

def unit_snf_diag(diag):
    return all(x in (0, 1, -1) for x in diag)

def contract_rows(S):
    cols = [c.IDX[w] for w in S]
    rows = []
    for j in range(5):
        rem = [str(x) for x in range(5) if x != j]
        for u in [''.join(p) for p in itertools.permutations(rem)]:
            row = [0]*9
            for idx, col in enumerate(cols):
                if c.delete(c.W5[col], {str(j)}) == u:
                    row[idx] = 1
            rows.append(row)
    return rows

def canonical_nullspace(rows, n):
    if not rows:
        out = []
        for j in range(n):
            v = [0]*n; v[j] = 1; out.append(v)
        return out
    ns = sp.Matrix(rows).nullspace()
    out = []
    for v in ns:
        L = 1
        for x in v:
            L = sp.ilcm(L, sp.denom(x))
        ints = [int(x*L) for x in v]
        g = 0
        for x in ints:
            g = gcd(g, abs(x))
        ints = [int(x//g) for x in ints]
        first = next(x for x in ints if x)
        if first < 0:
            ints = [-x for x in ints]
        out.append(ints)
    return out

def mu_mat(idx):
    r, q = idx // 3, idx % 3
    return [[1 if (i, j) == (r, q) else 0 for j in range(3)] for i in range(3)]

def mm(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

def eval_vec_matrix(vec, S, T):
    out = [[0]*3 for _ in range(3)]
    for coef, w in zip(vec, S):
        if coef == 0:
            continue
        M = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
        for ch in w:
            M = mm(M, T[int(ch)])
        for i in range(3):
            for j in range(3):
                out[i][j] += coef * M[i][j]
    return out

def is_scalar_E(M, mu, scalar):
    E = mu_mat(mu)
    for i in range(3):
        for j in range(3):
            if M[i][j] != scalar * E[i][j]:
                return False
    return True

def main():
    t0 = time.time()
    raw = {}
    for k in (1, 2, 3, 4):
        path = os.path.join(HERE, 'data', f'residual_c{k}.out')
        Ss = load_lines(path)
        assert len(Ss) == EXPECT['raw_counts'][k], (k, len(Ss))
        assert len(set(Ss)) == len(Ss), ('duplicate raw line', k)
        raw[k] = Ss
    allS = sorted(set().union(*[set(v) for v in raw.values()]))
    assert len(allS) == EXPECT['raw_total'] and len(allS) == sum(len(raw[k]) for k in raw)
    print('CHECK residual scan counts: c=1..4 =', [len(raw[k]) for k in (1,2,3,4)],
          'total', len(allS))
    for k in (1, 2, 3, 4):
        assert all(residual_filter(S) for S in raw[k]), ('residual predicate fail', k)
    print('CHECK all', len(allS), 'raw residual supports pass the exact residual filters')
    # Orbits
    canon = {S: canonical_orbit(S) for S in allS}
    reps = sorted(set(canon.values()))
    assert len(reps) == EXPECT['orbits']
    orbit_sizes = {r: len(orbit_images(r)) for r in reps}
    assert Counter(orbit_sizes.values()) == Counter(EXPECT['orbit_sizes'])
    assert sum(orbit_sizes.values()) == EXPECT['residual_support_total']
    print('CHECK orbit census: 670 orbits, size distribution 654x240 + 16x120 = 158880 supports')
    # c=1 orbits equal C_9
    c1_tags = defaultdict(set)
    for S in raw[1]:
        c1_tags[canon[S]].add(1)
    c1_reps = [r for r in reps if c1_tags[r]]
    assert len(c1_reps) == EXPECT['C9_orbits']
    C9 = set()
    for C in c.all_min_kernel_supports():
        for w in c.W5:
            if w in C:
                continue
            if all(not c.ADJ[c.IDX[w]][c.IDX[u]] for u in C):
                C9.add(tuple(sorted(C | {w})))
    assert len(C9) == EXPECT['C9_supports']
    U = set()
    for r in c1_reps:
        U |= orbit_images(r)
    assert U == C9
    nonC9 = [r for r in reps if r not in set(c1_reps)]
    assert len(nonC9) == EXPECT['outside_C9_orbits']
    assert sum(orbit_sizes[r] for r in nonC9) == EXPECT['outside_C9_supports']
    print('CHECK c=1 residual orbits = exact 2,280-support C_9 class (11 orbits); 659 orbits = 156600 supports outside C_9')
    # Load template metadata/results and verify coverage vs recomputed cases
    cases_meta = json.load(open(os.path.join(HERE, 'data', 'template_cases.json')))
    # parse template results
    text = open(os.path.join(HERE, 'data', 'template_results.txt')).read().splitlines()
    idx = 0; results = {}
    while idx < len(text):
        toks = text[idx].split(); assert toks[0] == 'CASE'
        cid = int(toks[1]); conn = int(toks[2]); ne = int(toks[3]); idx += 1
        edges = []
        for _ in range(ne):
            t = text[idx].split(); idx += 1; assert t[0] == 'EDGE'
            p = 1; ca = int(t[p]); cb = int(t[p+1]); p += 2
            T0 = [int(t[p+k]) for k in range(5)]; p += 5
            j = int(t[p]); alt = int(t[p+1]); mu = int(t[p+2]); d = int(t[p+3]); p += 4
            lines = []
            for k in range(d):
                lines.append((int(t[p]), int(t[p+1]))); p += 2
            assert p == len(t)
            edges.append({'ca': ca, 'cb': cb, 'T0': T0, 'j': j, 'alt': alt,
                          'mu': mu, 'd': d, 'lines': lines})
        results[cid] = {'connected': conn, 'edges': edges}
    assert len(results) == len(cases_meta)
    meta_by_case = {(rec['rep'], tuple(rec['cut'][0]), tuple(rec['cut'][1])): rec for rec in cases_meta}
    assert len(meta_by_case) == len(cases_meta)
    expected_keys = set()
    rep_recomputed = []
    total_edges = 0
    cut_snf_stats = Counter()
    k_snf_outside = 0
    eligible_count = 0
    reps_with_eligible = 0
    no_eligible_outside = 0
    for ri, r in enumerate(reps):
        S = list(r)
        inC9 = U and r in set(c1_reps)
        comps = c.pair_components(S)
        # K matrix SNF for outside C9
        if not inC9:
            diag = snf_diag(sp.Matrix(contract_rows(S)))
            assert diag == [1]*9, ('K not full rank all fields', ri, diag)
            k_snf_outside += 1
        # all 15 cut matrices
        cuts_here = []
        for (a, b) in c.CUTS:
            sub = c.cut_submatrix(S, a, b)
            M = sp.Matrix(sub)
            diag = snf_diag(M)
            assert unit_snf_diag(diag), ('nonunit cut SNF', ri, a, b, diag)
            cut_snf_stats[tuple(sorted(set(diag)))] += 1
            basis = canonical_nullspace(sub, 9)
            if basis:
                forced = [i for i in range(9) if all(v[i] == 0 for v in basis)]
                if not forced:
                    cuts_here.append((a, b, basis))
        if cuts_here:
            reps_with_eligible += 1
        else:
            if not inC9:
                no_eligible_outside += 1
        for (a, b, basis) in cuts_here:
            eligible_count += 1
            key = (ri, a, b)
            expected_keys.add(key)
            assert key in meta_by_case, ('missing meta case', key)
            rec = meta_by_case[key]
            # verify basis equals meta basis, comp-supported, private, basis SNF unit
            assert rec['basis'] == basis, ('basis mismatch', key)
            d = len(basis)
            comp_of = []
            supps = []
            for v in basis:
                assert all(x in (-1, 0, 1) for x in v)
                supp = set(i for i, x in enumerate(v) if x != 0)
                assert supp
                supps.append(supp)
                cids = [ci for ci, comp in enumerate(comps) if supp <= set(comp)]
                assert len(cids) == 1, ('basis not in one component', key)
                comp_of.append(cids[0])
            assert rec['comp_of'] == comp_of, ('comp_of mismatch', key)
            assert set().union(*supps) == set(range(9)), ('not covering', key)
            for k, supp in enumerate(supps):
                others = set().union(*[supps[j] for j in range(d) if j != k]) if d > 1 else set()
                priv = sorted(supp - others)
                assert priv and all(abs(basis[k][i]) == 1 for i in priv), ('private fail', key, k)
            B = sp.Matrix([[basis[k][i] for k in range(d)] for i in range(9)])
            assert all(x in (0, 1, -1) for x in snf_diag(B)), ('basis SNF fail', key)
            # verify templates for this case
            cid = rec['case_id']
            res = results[cid]
            assert res['connected'] == 1
            nc = len(comps)
            par = list(range(nc))
            def find(x):
                while par[x] != x:
                    par[x] = par[par[x]]; x = par[x]
                return x
            for e in res['edges']:
                total_edges += 1
                ca, cb = e['ca'], e['cb']
                assert 0 <= ca < nc and 0 <= cb < nc and ca != cb
                T0 = [mu_mat(x) for x in e['T0']]
                # T(t) = T0 with x_j -> T0_j + t*E_alt.  Because every word
                # uses x_j exactly once, checking t=0,1,2 verifies the affine
                # identity for all t exactly (three points determine a line).
                Tadd = []
                for tval in (0, 1, 2):
                    Tt = [M[:] for M in T0]
                    Ealt = mu_mat(e['alt'])
                    Tt[e['j']] = [[Tt[e['j']][i][q] + tval*Ealt[i][q] for q in range(3)]
                                  for i in range(3)]
                    Tadd.append(Tt)
                mu = e['mu']
                a = [e['lines'][k][0] for k in range(d)]
                b = [e['lines'][k][1] for k in range(d)]
                assert all(x in (-1, 0, 1) for x in a + b)
                for k, v in enumerate(basis):
                    for tval in (0, 1, 2):
                        assert is_scalar_E(eval_vec_matrix(v, S, Tadd[tval]),
                                           mu, a[k] + b[k]*tval)
                nzA = [k for k in range(d) if comp_of[k] == ca and (a[k] != 0 or b[k] != 0)]
                nzB = [k for k in range(d) if comp_of[k] == cb and (a[k] != 0 or b[k] != 0)]
                nzO = [k for k in range(d) if comp_of[k] not in (ca, cb) and (a[k] != 0 or b[k] != 0)]
                assert len(nzO) == 0 and len(nzA) == 1 and len(nzB) == 1
                kA, kB = nzA[0], nzB[0]
                assert ((b[kA] == 0 and a[kA] != 0 and b[kB] != 0) or
                        (b[kB] == 0 and a[kB] != 0 and b[kA] != 0))
                ra, rb = find(ca), find(cb)
                if ra != rb:
                    par[ra] = rb
            assert len({find(i) for i in range(nc)}) == 1
            rep_recomputed.append(key)
    assert eligible_count == EXPECT['eligible_cases'], eligible_count
    assert reps_with_eligible == EXPECT['reps_with_eligible'], reps_with_eligible
    assert total_edges == EXPECT['template_edges'], total_edges
    assert len(expected_keys) == len(cases_meta)
    assert k_snf_outside == EXPECT['outside_C9_orbits']
    assert cut_snf_stats == Counter({(0, 1): 10038, (1,): 12}), cut_snf_stats
    print('CHECK all 659 outside-C9 residual reps have K cap P[S]=0 over every field (120x9 SNF = 1^9)')
    print('CHECK all 10050 cut matrices have unit nonzero Smith invariant factors (10038 rank-deficient, 12 full rank)')
    print('CHECK 752 full-support-eligible (rep,cut) cases: unit basis SNF, component-supported, private coordinates')
    print('CHECK 911 exact matrix-unit template edges on 752 cases: all evaluations and sparse criteria pass; every component graph connected')
    print('CHECK eligible-case coverage: 752 cases, 657 reps with eligible cuts, 2 outside-C9 reps with none')
    print('CHECK total elapsed seconds:', round(time.time() - t0, 1))
    print('=== ALL BD-14 PART-4 SIZE-9 CHECKS PASSED (EVERY FIELD) ===')

if __name__ == '__main__':
    main()
