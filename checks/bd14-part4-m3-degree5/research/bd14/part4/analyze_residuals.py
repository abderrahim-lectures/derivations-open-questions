#!/usr/bin/env python3
"""Analyze residual supports for BD-14 part 4: components, K-partner, cut spaces,
full-support eligibility and Smith unit checks. Exact integer/rational arithmetic."""
import sys, os, json, time, itertools
from collections import defaultdict, Counter
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as c

def load_supports(path):
    out = []
    with open(path) as f:
        for line in f:
            toks = line.strip().split()
            if not toks: continue
            if toks[0] == 'checked':
                continue
            out.append(tuple(sorted(toks)))
    return out

def analyze_support(S, check_snf=True):
    n = len(S)
    comps = c.pair_components(S)
    comp_sizes = sorted(len(x) for x in comps)
    fp, ex = c.fails_partner(S)
    rec = {'S': list(S), 'comp_sizes': comp_sizes, 'ncomp': len(comps),
           'partner_fail': fp}
    cuts_info = []
    for (a, b) in c.CUTS:
        sub = c.cut_submatrix(S, a, b)
        M = sp.Matrix(sub)
        # unit SNF check only if requested
        snf_ok = c.unit_snf(M) if check_snf else None
        basis = c.canonical_nullspace(sub, n)
        if basis:
            forced = [i for i in range(n) if all(v[i] == 0 for v in basis)]
            eligible = (len(forced) == 0)
            # component support check
            comp_of = []
            comp_supported = True
            for v in basis:
                supp = set(i for i, x in enumerate(v) if x != 0)
                cids = [k for k, comp in enumerate(comps) if supp <= set(comp)]
                if len(cids) == 1:
                    comp_of.append(cids[0])
                else:
                    comp_supported = False
                    comp_of.append(None)
            cuts_info.append({'cut': [list(a), list(b)], 'dim': len(basis),
                              'snf_unit': snf_ok, 'eligible': eligible,
                              'forced': forced, 'basis': basis,
                              'comp_of': comp_of,
                              'comp_supported': comp_supported})
    rec['cuts'] = cuts_info
    rec['eligible_cuts'] = [ci for ci in cuts_info if ci['eligible']]
    return rec

def canonical_orbits(supports):
    seen = {}
    reps = []
    for S in supports:
        can = c.canonical_orbit(S, use_reversal=True)
        if can not in seen:
            seen[can] = []
        seen[can].append(S)
    reps = sorted(seen.keys())
    return reps, seen

if __name__ == '__main__':
    path = sys.argv[1]
    outpath = sys.argv[2] if len(sys.argv) > 2 else None
    anal = '--analyze' in sys.argv
    Ss = load_supports(path)
    print('loaded raw lines:', len(Ss), 'distinct:', len(set(Ss)))
    Ss = sorted(set(Ss))
    t0 = time.time()
    reps, orbit_map = canonical_orbits(Ss)
    print('distinct orbits S5 x reversal:', len(reps), 'canon time', round(time.time()-t0, 2))
    out = []
    if anal:
        n = len(Ss[0])
        for i, S in enumerate(reps):
            rec = analyze_support(list(S), check_snf=True)
            rec['orbit_size_in_file'] = len(orbit_map[S])
            out.append(rec)
            if (i+1) % 100 == 0:
                print('analyzed', i+1, '/', len(reps), 'sec', round(time.time()-t0, 1), flush=True)
        print('eligible rep-cut pairs:', sum(len(r['eligible_cuts']) for r in out))
        print('reps with >=1 eligible cut:', sum(1 for r in out if r['eligible_cuts']))
        print('component-supported eligible reps:', sum(1 for r in out if any(ci['comp_supported'] for ci in r['eligible_cuts'])))
        print('all eligible cuts component-supported:', all(all(ci['comp_supported'] for ci in r['eligible_cuts']) for r in out))
        print('any nonunit SNF among eligible cuts:', any(not ci['snf_unit'] for r in out for ci in r['eligible_cuts']))
        print('any nonunit SNF among all cuts:', any(not ci['snf_unit'] for r in out for ci in r['cuts']))
    if outpath:
        with open(outpath, 'w') as f:
            json.dump(out, f)
        print('wrote', outpath)
