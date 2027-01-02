#!/usr/bin/env python3
"""Independent exact verifier for the size-9 cut templates.

Reads data/template_cases.json and data/template_results.txt. For every case:
- rebuild S, basis, comp_of;
- for every recorded edge, rebuild T0,T1=replace x_j by alt as 3x3 integer
  matrices; check every basis vector evaluates at T0 to a_k E_mu and at T1 to
  b_k E_mu exactly with a_k,b_k in {-1,0,1};
- check the sparse template conditions: outside the two components all lines
  are (0,0); exactly one nonzero vector in each of the two components; one is
  constant nonzero (a!=0,b=0), the other has nonzero slope b!=0;
- check the recorded edges connect all pair components.
"""
import sys, os, json, itertools
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as c

def mu_mat(idx):
    r, q = idx // 3, idx % 3
    return [[1 if (i, j) == (r, q) else 0 for j in range(3)] for i in range(3)]

def mm(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

def eval_vec_matrix(vec, S, T):
    # T list of 3x3 integer matrices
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
    cases = json.load(open(os.path.join(HERE, 'data', 'template_cases.json')))
    text = open(os.path.join(HERE, 'data', 'template_results.txt')).read().splitlines()
    # parse results
    idx = 0
    results = {}
    while idx < len(text):
        toks = text[idx].split()
        assert toks[0] == 'CASE'
        cid = int(toks[1]); conn = int(toks[2]); ne = int(toks[3])
        idx += 1
        edges = []
        for _ in range(ne):
            t = text[idx].split(); idx += 1
            assert t[0] == 'EDGE'
            p = 1
            ca = int(t[p]); cb = int(t[p+1]); p += 2
            T0 = [int(t[p+k]) for k in range(5)]; p += 5
            j = int(t[p]); alt = int(t[p+1]); mu = int(t[p+2]); d = int(t[p+3]); p += 4
            lines = []
            for k in range(d):
                a = int(t[p]); b = int(t[p+1]); p += 2
                lines.append((a, b))
            assert p == len(t)
            edges.append({'ca': ca, 'cb': cb, 'T0': T0, 'j': j, 'alt': alt,
                          'mu': mu, 'd': d, 'lines': lines})
        results[cid] = {'connected': conn, 'edges': edges}
    assert len(results) == len(cases)
    total_edges = 0
    for rec in cases:
        cid = rec['case_id']
        res = results[cid]
        assert res['connected'] == 1
        S = [c.W5[i] for i in rec['S_idx']]
        vecs = rec['basis']
        comp = rec['comp_of']
        nc = rec['ncomp']
        d = len(vecs)
        assert d == len(comp)
        # component sizes via pair graph
        comps = c.pair_components(S)
        assert len(comps) == nc
        # each basis vector supported in its claimed component
        for k, v in enumerate(vecs):
            supp = set(i for i, x in enumerate(v) if x != 0)
            assert supp <= set(comps[comp[k]]), (cid, k)
        # check connected graph on components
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
            T1 = [M[:] for M in T0]
            T1[e['j']] = mu_mat(e['alt'])
            mu = e['mu']
            a = [e['lines'][k][0] for k in range(d)]
            b = [e['lines'][k][1] for k in range(d)]
            assert all(x in (-1, 0, 1) for x in a+b)
            for k, v in enumerate(vecs):
                M0 = eval_vec_matrix(v, S, T0)
                M1 = eval_vec_matrix(v, S, T1)
                assert is_scalar_E(M0, mu, a[k]), ('T0 eval', cid, k)
                assert is_scalar_E(M1, mu, b[k]), ('T1 eval', cid, k)
            # sparse criteria
            nzA = [k for k in range(d) if comp[k] == ca and (a[k] != 0 or b[k] != 0)]
            nzB = [k for k in range(d) if comp[k] == cb and (a[k] != 0 or b[k] != 0)]
            nzO = [k for k in range(d) if comp[k] not in (ca, cb) and (a[k] != 0 or b[k] != 0)]
            assert len(nzO) == 0 and len(nzA) == 1 and len(nzB) == 1, (cid, ca, cb, nzO, nzA, nzB)
            kA, kB = nzA[0], nzB[0]
            cond = ((b[kA] == 0 and a[kA] != 0 and b[kB] != 0) or
                    (b[kB] == 0 and a[kB] != 0 and b[kA] != 0))
            assert cond, ('sparse criterion', cid, ca, cb, a[kA], b[kA], a[kB], b[kB])
            ra, rb = find(ca), find(cb)
            if ra != rb:
                par[ra] = rb
        assert len({find(i) for i in range(nc)}) == 1, ('not connected', cid)
    print('cases verified:', len(cases), 'edges verified:', total_edges)
    print('ALL SIZE-9 CUT TEMPLATE CERTIFICATES VERIFIED OVER Z (EVERY FIELD)')

if __name__ == '__main__':
    main()
