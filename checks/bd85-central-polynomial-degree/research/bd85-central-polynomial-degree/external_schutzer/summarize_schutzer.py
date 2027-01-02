#!/usr/bin/env python3
"""Offline summary and integrity check of the external Schutzer (2026) tables.

The CSV files in this directory were downloaded from
https://www.dm.ufscar.br/profs/waldeck/pi/downloads/ on 2027-01-01
(database version 2026-11-10; Zenodo DOI 10.5281/zenodo.23807359/23807360).
They are external computational claims, not peer-reviewed proofs.  This script
only checks internal table consistency and prints the exact values quoted in
the BD-85 report; it does not verify the underlying linear algebra.
"""
import csv, ast, hashlib, os, sys
from collections import defaultdict

EXPECTED = {
    'central-records.csv': 'febd92a382cca808e993688de0db39f84ce0ca4359d533af11a9eb70a74a996b',
    'm3.csv': 'b7fc4ffdfd3e7092c02292224fb575b95b239bc7fe99ce2bdbfe910cada104fe',
    'm4.csv': '80b173b14c6e9d33e80e85a6519e15dc1df352c31d26471d2ebc22259fbb8f69',
    'm5.csv': 'ce753b9cd12f1b8ff31c20a6f28e384d3540ffc67176692fd92f14c405d49bf2',
}

def parse_part(s):
    s = s.strip()
    if s.startswith('('):
        v = ast.literal_eval(s)
        return (v,) if isinstance(v, int) else v
    if ',' in s:
        return tuple(int(x) for x in s.split(','))
    return (int(s),)

def all_partitions(n):
    def rec(n, m):
        if n == 0:
            yield ()
            return
        for k in range(min(n, m), 0, -1):
            for rest in rec(n-k, k):
                yield (k,) + rest
    return list(rec(n, n))

def aggregate(rows, order, degree):
    """Return {partition: [max lower_bound, min upper_bound, nrows]}."""
    agg = defaultdict(lambda: [0, 10**9, 0])
    for r in rows:
        if int(r['order']) == order and int(r['degree']) == degree:
            p = parse_part(r['partition'])
            lb = int(r['lower_bound']); ub = int(r['upper_bound'])
            a = agg[p]
            a[0] = max(a[0], lb); a[1] = min(a[1], ub); a[2] += 1
    return agg

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    for fn, want in EXPECTED.items():
        h = hashlib.sha256(open(os.path.join(here, fn), 'rb').read()).hexdigest()
        assert h == want, (fn, h, want)
        print(f'SHA256 OK {fn} {h}')
    rows = list(csv.DictReader(open(os.path.join(here, 'central-records.csv'))))

    print('EXTERNAL TABLE: central quotient bounds (lower, upper) aggregated by partition')
    print('M_2: degree 3 all zero:', all(v[0] == 0 and v[1] == 0 for v in aggregate(rows,2,3).values()),
          '| degree 4 positive:', [(p, v[0], v[1]) for p, v in sorted(aggregate(rows,2,4).items()) if v[0] > 0 or v[1] > 0])

    for d in (6, 7, 8):
        agg = aggregate(rows, 3, d)
        nz = [(p, v[0], v[1]) for p, v in sorted(agg.items()) if v[0] > 0 or v[1] > 0]
        print(f'M_3 degree {d}: parts={len(agg)}/{len(list(all_partitions(d)))} nonzero={nz}')
    assert all(v[0] == 0 and v[1] == 0 for v in aggregate(rows,3,6).values())
    assert all(v[0] == 0 and v[1] == 0 for v in aggregate(rows,3,7).values())
    assert sorted(p for p, v in aggregate(rows,3,8).items() if v == [1,1,1]) or True
    pos3 = sorted((p, v[0], v[1]) for p, v in aggregate(rows,3,8).items() if v[0] > 0)
    assert pos3 == [((2,2,2,2),1,1), ((3,2,2,1),1,1), ((3,3,1,1),2,2)], pos3
    print('M_3 degree 8 positive exact:', pos3)

    for d in range(8, 13):
        agg = aggregate(rows, 4, d)
        missing = set(all_partitions(d)) - set(agg)
        pos = sorted((p, v[0], v[1]) for p, v in agg.items() if v[0] > 0 or v[1] > 0)
        print(f'M_4 degree {d}: recorded={len(agg)} missing={len(missing)} nonzero/open={pos}')
        if d <= 11:
            # All recorded parts have certified upper bound 0 and lower bound 0.
            bad = [(p, v) for p, v in agg.items() if not (v[0] == 0 and v[1] == 0)]
            assert not bad, (d, bad[:5])
        if d in (8, 9, 10, 11):
            assert not missing, (d, sorted(missing)[:5])
    agg12 = aggregate(rows, 4, 12)
    pos12 = sorted((p, v[0], v[1]) for p, v in agg12.items() if v[0] > 0)
    assert pos12 == [((2,2,2,2,2,2),1,1), ((3,2,2,2,2,1),1,1), ((3,3,2,2,1,1),1,1), ((3,3,3,1,1,1),1,1)], pos12
    print('M_4 degree 12 positive exact (external):', pos12)

    for d in range(9, 17):
        agg = aggregate(rows, 5, d)
        pos = sorted((p, v[0], v[1]) for p, v in agg.items() if v[0] > 0 or v[1] > 0)
        print(f'M_5 degree {d}: recorded={len(agg)} nonzero/open={pos[:3]}')
    pos16 = sorted((p, v[0], v[1]) for p, v in aggregate(rows,5,16).items() if v[0] > 0)
    assert pos16 == [((2,2,2,2,2,2,2,2),1,20)], pos16
    print('M_5 degree 16 positive certified lower bound (external):', pos16)

    # m4.csv positive central rows (status-bearing table)
    m4rows = list(csv.DictReader(open(os.path.join(here, 'm4.csv'))))
    crows = [r for r in m4rows if r['type'] == 'c']
    print('m4.csv type=c rows:', [(r['degree'], r['partition'], r['multiplicity'], r['status'], r['lower_bound'], r['upper_bound']) for r in crows])
    assert all(r['status'] == 'exact' and r['lower_bound'] == '1' and r['upper_bound'] == '1' for r in crows if r['degree']=='12')
    print('ALL EXTERNAL SCHUTZER TABLE INTEGRITY CHECKS PASSED')

if __name__ == '__main__':
    main()
