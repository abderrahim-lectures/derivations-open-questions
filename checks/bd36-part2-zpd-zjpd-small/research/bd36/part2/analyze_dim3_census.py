#!/usr/bin/env python3
"""Analyze exact dimension-3 associative algebra orbits over F_q (q=2,3)."""
import sys, os, re, json, itertools, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'research', 'bd36'))
from zpd_core import Algebra, rank_mat

def parse_out(path):
    txt = open(path).read().splitlines()
    m = re.match(r'q (\d+) assoc (\d+) classes (\d+)', txt[0])
    q, assoc, classes = map(int, m.groups())
    reps = [int(l.split()[1]) for l in txt if l.startswith('REP ')]
    assert len(reps) == classes
    return q, assoc, classes, reps

def parse_orbits(path):
    d = {}
    for l in open(path):
        m = re.search(r'code=(\d+) orbit=(\d+)', l)
        if m:
            d[int(m.group(1))] = int(m.group(2))
    return d

def decode(code, q):
    mult = [[[0]*3 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                mult[i][j][k] = code % q
                code //= q
    return mult

def decide_c(A, jordan):
    n = A.n; p = A.p
    parts = []
    for i in range(n):
        for j in range(n):
            parts.append(' '.join(str(A.mult[i][j][k]) for k in range(n)))
    inp = f"{p} {n} {1 if jordan else 0}\n" + ' '.join(parts) + '\n'
    out = list(map(int, subprocess.check_output([DEC], input=inp.encode()).decode().split()))
    return dict(rank=out[3], dim_ker=out[4], dim_U=out[5], ok=bool(out[6]), gap=out[4]-out[5])

def check_assoc(A):
    m = A.mult; p = A.p
    for i in range(3):
        for j in range(3):
            for k in range(3):
                ab = m[i][j]; bc = m[j][k]
                L = [sum(ab[q]*m[q][k][t] for q in range(3)) % p for t in range(3)]
                R = [sum(bc[q]*m[i][q][t] for q in range(3)) % p for t in range(3)]
                if L != R:
                    return False
    return True

def find_identity(A):
    p = A.p; n = A.n; m = A.mult
    def mv(x, y):
        return [sum(x[a]*y[b]*m[a][b][t] for a in range(n) for b in range(n)) % p for t in range(n)]
    for v in itertools.product(range(p), repeat=n):
        if not any(v):
            continue
        ok = True
        for i in range(n):
            e = [1 if a == i else 0 for a in range(n)]
            if mv(list(v), e) != e or mv(e, list(v)) != e:
                ok = False; break
        if ok:
            return list(v)
    return None

def main():
    q = int(sys.argv[1]); outpath = sys.argv[2]; errpath = sys.argv[3]
    qq, assoc, classes, reps = parse_out(outpath)
    assert qq == q
    orb = parse_orbits(errpath)
    rows = []; stats = {}
    for idx, code in enumerate(reps, 1):
        A = Algebra(q, decode(code, q), f'F{q}_dim3_{idx}')
        assert check_assoc(A)
        z = decide_c(A, False); j = decide_c(A, True)
        idv = find_identity(A)
        comm = all(A.mult[i][j] == A.mult[j][i] for i in range(3) for j in range(3))
        a2 = rank_mat([A.mult[i][j] for i in range(3) for j in range(3)], q)
        r = dict(index=idx, code=code, orbit=orb[code], commutative=comm,
                 has_identity=idv is not None, identity=idv, dim_A2=a2,
                 zpd=z['ok'], zJpd=j['ok'], zpd_rank=z['rank'], zpd_U=z['dim_U'],
                 zpd_ker=z['dim_ker'], zpd_gap=z['gap'], zJpd_rank=j['rank'],
                 zJpd_U=j['dim_U'], zJpd_ker=j['dim_ker'], zJpd_gap=j['gap'])
        rows.append(r)
        key = ('Y' if z['ok'] else 'N', 'Y' if j['ok'] else 'N')
        stats[key] = stats.get(key, 0) + 1
        print(f"DIM3 q={q} idx={idx:2d} code={code} orbit={r['orbit']:4d} comm={int(comm)} has1={int(r['has_identity'])} A2={a2} "
              f"zpd={'Y' if z['ok'] else 'N'} U={z['dim_U']}/ker={z['dim_ker']} gap={z['gap']} "
              f"zJpd={'Y' if j['ok'] else 'N'} U={j['dim_U']}/ker={j['dim_ker']} gap={j['gap']}")
    assert len(rows) == classes
    assert sum(r['orbit'] for r in rows) == assoc
    expected = {2: {('Y','Y'): 18, ('N','Y'): 10},
                3: {('Y','Y'): 13, ('Y','N'): 7, ('N','N'): 10}}
    assert stats == expected[q], (stats, expected[q])
    print(f"DIM3_SUMMARY q={q} labeled_assoc={assoc} isom_classes={classes} orbit_sum={sum(r['orbit'] for r in rows)} stats={stats}")
    json.dump(dict(field=f'F_{q}', labeled_associative_tables=assoc, gl_orbits=classes,
                   stats={f'{a},{b}':v for (a,b),v in stats.items()}, classes=rows),
              open(os.path.join(HERE, f'census_dim3_f{q}.json'), 'w'), indent=1, sort_keys=True)

DEC = os.path.join(ROOT, '.scratch', 'bd36', 'part2', 'decide')
if __name__ == '__main__':
    main()
