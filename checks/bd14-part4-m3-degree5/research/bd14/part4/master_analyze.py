#!/usr/bin/env python3
"""Full per-orbit analysis of the 670 residual size-9 orbits."""
import sys, os, json, time, itertools
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as c
import analyze_residuals as a
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))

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

def rank_frac(rows, n=9):
    A = [[Fraction(x) for x in r] for r in rows]
    m = len(A); r = 0
    for col in range(n):
        piv = None
        for i in range(r, m):
            if A[i][col] != 0:
                piv = i; break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = A[r][col]
        A[r] = [x/inv for x in A[r]]
        for i in range(r+1, m):
            if A[i][col] != 0:
                f = A[i][col]; Ai = A[i]; Ar = A[r]
                A[i] = [Ai[j] - f*Ar[j] for j in range(n)]
        r += 1
    return r

def main():
    t0 = time.time()
    census = json.load(open(os.path.join(HERE, 'data', 'master_census.json')))
    MINS = c.all_min_kernel_supports()
    out = []
    for i, rec in enumerate(census['reps']):
        S = rec['support']
        ar = a.analyze_support(S, check_snf=True)
        # K rank and in C9
        kr = rank_frac(contract_rows(S))
        comps = c.pair_components(S)
        inC9 = False
        for comp in comps:
            if len(comp) == 1:
                rest = frozenset(S[k] for k in range(9) if k != comp[0])
                if rest in MINS:
                    inC9 = True
        ar['index'] = rec['index']
        ar['orbit_size'] = rec['orbit_size']
        ar['raw_tag_counts'] = rec['raw_tag_counts']
        ar['K_rank_Q'] = kr
        ar['K_dim_Q'] = 9 - kr
        ar['in_C9'] = inC9
        # private coordinates and component support for eligible cuts
        for ci in ar['cuts']:
            basis = ci['basis']
            supps = [set(k for k, x in enumerate(v) if x != 0) for v in basis]
            priv = []
            for k, s in enumerate(supps):
                others = set().union(*[supps[j] for j in range(len(supps)) if j != k]) if len(supps) > 1 else set()
                priv.append(sorted(s - others))
            ci['private'] = priv
            ci['all_private'] = all(bool(p) for p in priv)
            ci['supports_basis'] = [sorted(s) for s in supps]
            ci['union_support'] = sorted(set().union(*supps)) if supps else []
        out.append(ar)
        if (i+1) % 100 == 0:
            print('analyzed', i+1, 'sec', round(time.time()-t0, 1), flush=True)
    json.dump(out, open(os.path.join(HERE, 'data', 'master_analysis.json'), 'w'))
    st = Counter()
    for r in out:
        st['reps'] += 1
        st['in_C9'] += int(r['in_C9'])
        st['K0'] += int(r['K_dim_Q'] == 0)
        st['K_nonzero'] += int(r['K_dim_Q'] != 0)
        st['comp' + str(tuple(r['comp_sizes']))] += 1
        st['has_eligible'] += int(bool(r['eligible_cuts']))
        st['eligible_total'] += len(r['eligible_cuts'])
        for ci in r['cuts']:
            st['all_snf_unit_' + str(ci['snf_unit'])] += 1
        for ci in r['eligible_cuts']:
            st['elig_snf_unit_' + str(ci['snf_unit'])] += 1
            st['elig_comp_supp_' + str(ci['comp_supported'])] += 1
            st['elig_private_' + str(ci['all_private'])] += 1
            st['elig_dim_' + str(ci['dim'])] += 1
            st['elig_comps_' + str(tuple(sorted(Counter(ci['comp_of']).values())))] += 1
    print(st)
    print('total reps', len(out), 'time', round(time.time()-t0, 1))

if __name__ == '__main__':
    main()
