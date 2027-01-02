#!/usr/bin/env python3
"""Extract eligible (rep,cut) template-search cases from master_analysis.json."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as c
HERE = os.path.dirname(os.path.abspath(__file__))

def main():
    data = json.load(open(os.path.join(HERE, 'data', 'master_analysis.json')))
    cases = []
    for r in data:
        if r.get('in_C9'):
            continue
        rep = r['index']; S = r['S']
        Sidx = [c.IDX[w] for w in S]
        for ci in r['eligible_cuts']:
            assert ci['comp_supported'] and ci['all_private']
            a, b = ci['cut']
            cases.append({
                'case_id': len(cases),
                'rep': rep,
                'cut': ci['cut'],
                'S_idx': Sidx,
                'basis': ci['basis'],
                'comp_of': ci['comp_of'],
                'ncomp': len(set(ci['comp_of'])),
            })
    out = os.path.join(HERE, 'data', 'template_cases.json')
    json.dump(cases, open(out, 'w'))
    # simple text input for C++
    txt = os.path.join(HERE, 'data', 'template_cases.txt')
    with open(txt, 'w') as f:
        for rec in cases:
            f.write(f"CASE {rec['case_id']} {rec['rep']} {len(rec['basis'])} {rec['ncomp']} {rec['cut'][0][0]} {len(rec['cut'][0])} {rec['cut'][1][0]} {len(rec['cut'][1])}\n")
            f.write(' '.join(map(str, rec['S_idx'])) + '\n')
            f.write(' '.join(map(str, rec['comp_of'])) + '\n')
            for v in rec['basis']:
                f.write(' '.join(map(str, v)) + '\n')
    print('cases written:', len(cases), '->', txt)
    from collections import Counter
    print('ncomp distribution:', Counter(r['ncomp'] for r in cases))
    print('pair-search tasks:', sum(r['ncomp']*(r['ncomp']-1)//2 for r in cases))

if __name__ == '__main__':
    main()
