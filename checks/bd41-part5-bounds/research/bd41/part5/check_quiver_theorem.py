"""Exact and symbolic verification for the branching-quiver theorems.

No floating point, no random checks.  The all-fields lower bound is proved
in report.md; this script checks the finite algebra identities, the C5
independent-set obstruction, explicit decompositions, and the F2 exhaustive
enumeration.  (F2/F3 exhaustive |S| and membership counts are reproduced by
quiver_check.cpp, called from reproduce.sh.)
"""
import itertools, sys


def build_path_algebra(vertices, arrows, p):
    """Exact path algebra over F_p (p prime).  Returns (paths, names, mult, D).
    mult[i][j][k] is coefficient of basis k in e_i*e_j (0/1 for path algebra).
    """
    paths = [('v', i) for i in range(vertices)] + [(a,) for a in range(len(arrows))]
    def endpoints(pth):
        if pth[0] == 'v':
            return pth[1], pth[1]
        return arrows[pth[0]][0], arrows[pth[-1]][1]
    changed = True
    while changed:
        changed = False
        new = []
        for pth in paths:
            if pth[0] == 'v':
                continue
            _, tgt = endpoints(pth)
            for a in range(len(arrows)):
                if arrows[a][0] == tgt and (pth + (a,)) not in paths and (pth + (a,)) not in new:
                    new.append(pth + (a,))
        if new:
            paths.extend(new)
            changed = True
    idx = {pth: k for k, pth in enumerate(paths)}
    D = len(paths)
    mult = [[[0] * D for _ in range(D)] for _ in range(D)]
    for i, pth in enumerate(paths):
        for j, qth in enumerate(paths):
            ps, pt = endpoints(pth)
            qs, qt = endpoints(qth)
            r = None
            if pth[0] == 'v' and qth[0] == 'v':
                if pth == qth:
                    r = pth
            elif pth[0] == 'v':
                if ps == qs:
                    r = qth
            elif qth[0] == 'v':
                if pt == qs:
                    r = pth
            else:
                if pt == qs and pth + qth in idx:
                    r = pth + qth
            if r is not None:
                mult[i][j][idx[r]] = 1
    names = []
    for pth in paths:
        if pth[0] == 'v':
            names.append(f'e{pth[1]}')
        else:
            names.append(''.join(arrows[a][2] for a in pth))
    return paths, names, mult, D


def mul(p, mult, D, x, y):
    out = [0] * D
    for i in range(D):
        if x[i] % p == 0:
            continue
        for j in range(D):
            if y[j] % p == 0:
                continue
            c = (x[i] * y[j]) % p
            if c:
                # each product of basis paths is a single basis path here
                for k in range(D):
                    if mult[i][j][k]:
                        out[k] = (out[k] + c * mult[i][j][k]) % p
    return out


def add(p, x, y, sign=1):
    return [(a + sign * b) % p for a, b in zip(x, y)]


def basis_elt(names, basis_name):
    v = [0] * len(names)
    v[names.index(basis_name)] = 1
    return v


def main():
    vertices = 5
    arrows = [(0, 1, 'a'), (1, 2, 'b'), (2, 3, 'c'), (3, 4, 'd'), (1, 3, 'z')]
    print('=== Q and symbolic/all-field identities ===')
    print('vertices 0..4; arrows a:0->1, b:1->2, c:2->3, d:3->4, z:1->3')

    # Composable-arrow graph and C5 check
    unpacked = [(s, t) for s, t, _ in arrows]
    anames = [nm for _, _, nm in arrows]
    edges = set()
    for i, (si, ti) in enumerate(unpacked):
        for j, (sj, tj) in enumerate(unpacked):
            if ti == sj:
                edges.add(tuple(sorted((anames[i], anames[j]))))
    expected_edges = {tuple(sorted(e)) for e in
                      [('a', 'b'), ('b', 'c'), ('c', 'd'), ('d', 'z'), ('z', 'a')]}
    print('composable-arrow unordered edges:', sorted(edges))
    assert edges == expected_edges, 'arrow graph must be C5'
    # Check C5: alpha(C5)=2 and two independent sets cannot cover all 5 vertices.
    indep = []
    for r in range(1, 6):
        for comb in itertools.combinations(anames, r):
            s = set(comb)
            if all(not (u in s and v in s) for u, v in edges):
                indep.append(s)
    maxind = max(len(s) for s in indep)
    print('max independent-set size in C5:', maxind)
    assert maxind == 2
    covers = [(s1, s2) for s1 in indep for s2 in indep
              if set().union(s1, s2) == set(anames)]
    print('pairs of independent sets covering all 5 arrows:', len(covers))
    assert len(covers) == 0
    col = {'a': 0, 'b': 1, 'c': 0, 'd': 1, 'z': 2}
    assert all(col[u] != col[v] for u, v in edges)
    print('explicit proper 3-coloring of C5 exists, so chi(C5)=3')

    for p in (2, 3, 5, 7):
        paths, names, mult, D = build_path_algebra(vertices, arrows, p)
        # radical basis: names without e
        rad_names = [nm for nm in names if not nm.startswith('e')]
        assert rad_names == ['a', 'b', 'c', 'd', 'z', 'ab', 'az', 'bc', 'cd', 'zd',
                             'abc', 'azd', 'bcd', 'abcd']
        U = [0] * D
        U[names.index('e1')] = 1
        U[names.index('c')] = 1
        U[names.index('d')] = 1
        V = [0] * D
        V[names.index('e3')] = 1
        for nm in ('a', 'b', 'z'):
            V[names.index(nm)] = 1
        UV = mul(p, mult, D, U, V)
        VU = mul(p, mult, D, V, U)
        comm = add(p, UV, VU, sign=-1)
        expected = {}
        expected['a'] = p - 1  # -1
        expected['b'] = 1
        expected['c'] = 1
        expected['d'] = p - 1  # -1
        expected['z'] = 1
        expected['bc'] = p - 1  # -1
        expected['zd'] = p - 1  # -1
        for k, nm in enumerate(names):
            want = expected.get(nm, 0) % p
            assert comm[k] % p == want, (p, nm, comm[k], want)
        # Explicit 3-square-zero decomposition: (-a+c) + (b+z-bc) + (-d-zd)
        S1 = [0] * D; S1[names.index('c')] = 1; S1[names.index('a')] = p - 1
        S2 = [0] * D; S2[names.index('b')] = 1; S2[names.index('z')] = 1; S2[names.index('bc')] = p - 1
        S3 = [0] * D; S3[names.index('d')] = p - 1; S3[names.index('zd')] = p - 1
        for Si in (S1, S2, S3):
            sq = mul(p, mult, D, Si, Si)
            assert all(v % p == 0 for v in sq), ('not square-zero', p, Si, sq)
        total = add(p, add(p, S1, S2), S3)
        assert total == comm, ('decomposition mismatch', p, total, comm)
        print(f'p={p}: [U,V] = -a+b+c-d+z-bc-zd; S1=-a+c, S2=b+z-bc, S3=-d-zd; '
              f'all S_i^2=0 and S1+S2+S3=[U,V] verified')

    print('\n=== F2 exhaustive enumeration of S(FQ) and S+S ===')
    p = 2
    paths, names, mult, D = build_path_algebra(vertices, arrows, p)
    rad_names = [nm for nm in names if not nm.startswith('e')]
    r = len(rad_names)
    assert r == 14
    # Full basis vectors for radical elements; iterate 2^14 masks.
    def mask_to_vec(mask):
        v = [0] * D
        for i, nm in enumerate(rad_names):
            if (mask >> i) & 1:
                v[names.index(nm)] = 1
        return v
    S = []
    for mask in range(1 << r):
        v = mask_to_vec(mask)
        if all(c == 0 for c in mul(p, mult, D, v, v)):
            S.append(mask)
    Sset = set(S)
    print('|J| =', 1 << r, '|S| =', len(S), '(including 0)')
    assert len(S) == 2112
    # x = -a+b+c-d-z-bc-zd = a+b+c+d+z+bc+zd over F2
    xmask = 0
    for nm in ('a', 'b', 'c', 'd', 'z', 'bc', 'zd'):
        xmask |= 1 << rad_names.index(nm)
    assert xmask == 671
    assert xmask not in Sset
    total_reps = sum(1 for s in S if (xmask ^ s) in Sset)
    print('x mask =', xmask, '; number of ordered pairs (s,t) in S^2 with s+t=x:',
          total_reps)
    assert total_reps == 0
    missing = [m for m in range(1 << r) if not any((m ^ s) in Sset for s in S)]
    print('number of elements of J not in S+S:', len(missing))
    assert len(missing) == 512
    assert all((m & 31) == 31 for m in missing)
    print('all 512 missing elements have arrow coefficients a,b,c,d,z all 1 '
          '(arbitrary 9 higher-path coefficients)')
    print('x is one of the missing elements; therefore x requires >=3 square-zero summands.')

    print('\nALL QUIVER THEOREM CHECKS PASSED')


if __name__ == '__main__':
    main()
