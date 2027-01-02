"""Independent exact verification of the F_3[S_3] descent census.

All arithmetic is exact mod 3.  Z, J, K dimensions are computed by the
self-contained routines of cyclic_family.py (not the coordinator's code).
Run: python3 verify_descent.py
"""
import sys, itertools, time
sys.path.insert(0, '.')
import gf
from cyclic_family import enumerate_ZJK

p = 3

def s3_table():
    elems = list(itertools.permutations(range(3)))
    idx = {e: i for i, e in enumerate(elems)}
    n = 6
    am = [[[0] * n for _ in range(n)] for _ in range(n)]
    def comp(a, b):
        return tuple(a[b[i]] for i in range(3))
    for i, a in enumerate(elems):
        for j, b in enumerate(elems):
            am[i][j][idx[comp(a, b)]] = 1
    return am

def identity_vector(am):
    """Coordinates of two-sided identity in the given basis, or None."""
    d = len(am)
    eqs = []; rhs = []
    for j in range(d):
        for comp in range(d):
            eqs.append([am[a][j][comp] for a in range(d)])
            rhs.append(1 if comp == j else 0)
            eqs.append([am[j][a][comp] for a in range(d)])
            rhs.append(1 if comp == j else 0)
    # solve augmented rows
    M = [list(eqs[i]) + [rhs[i] % p] for i in range(len(eqs))]
    r = 0; pivots = []; k = d
    for c in range(k):
        piv = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(k + 1)]
        pivots.append(c); r += 1
        if r == len(M): break
    for i in range(r, len(M)):
        if M[i][k] % p: return None
    sol = [0] * k
    for i, c in enumerate(pivots): sol[c] = M[i][k] % p
    return sol

def is_subalgebra(am, basis):
    n = len(am)
    R, piv = gf.rref(list(basis), n, p)
    if not R: return True
    for i in range(len(R)):
        for j in range(len(R)):
            pr = gf.mult_of_vectors(am, R[i], R[j], p)
            if not gf.in_span(pr, R, piv, p): return False
    return True

def table_key(am):
    return tuple(tuple(tuple(row) for row in am[a]) for a in range(len(am)))

def unitize(am):
    m = len(am); N = m + 1
    um = [[[0] * N for _ in range(N)] for _ in range(N)]
    um[0][0][0] = 1 % p
    for i in range(m):
        um[0][i + 1][i + 1] = 1 % p
        um[i + 1][0][i + 1] = 1 % p
        for j in range(m):
            for k in range(m):
                um[i + 1][j + 1][k + 1] = am[i][j][k] % p
    return um

def mol(am):
    d = len(am)
    dimZ, dimJ, dimK = enumerate_ZJK(am, p)
    # rank of mu: A tensor A -> A (needed for nonunital tables)
    mu = [[0] * (d * d) for _ in range(d)]
    for i in range(d):
        for j in range(d):
            for kk in range(d):
                c = am[i][j][kk] % p
                if c:
                    mu[kk][i * d + j] = (mu[kk][i * d + j] + c) % p
    rankmu = gf.rank(mu, d * d, p)
    return dict(dim=d, rankmu=rankmu, dimZ=dimZ, dimJ=dimJ, dimK=dimK,
                defect=dimK - dimJ, zpd=(dimZ == d * d - rankmu))

print("=== Independent exact verification of F_3[S_3] descent ===")
t0 = time.time()
A = s3_table()
assert identity_vector(A) == [1, 0, 0, 0, 0, 0]
infoA = mol(A)
assert (infoA['dimZ'], infoA['dimJ'], infoA['dimK'], infoA['defect']) == (30, 26, 27, 1)
assert infoA['zpd']
print("[A] F3[S3]: dimZ=%d dimJ=%d dimK=%d defect=%d zpd=%s"
      % (infoA['dimZ'], infoA['dimJ'], infoA['dimK'], infoA['defect'], infoA['zpd']))

# Ideals and quotients of A
n = 6
ideals = []
for basis in gf.enumerate_subspaces(n, p):
    d = len(basis)
    if d == 0 or d == n or gf.is_ideal(A, basis, p):
        ideals.append(basis)
from collections import Counter
assert len(ideals) == 10
assert Counter(len(I) for I in ideals) == Counter({0: 1, 1: 2, 2: 1, 3: 2, 4: 1, 5: 2, 6: 1})
print("[B] two-sided ideals of A: %d, dimensions %s"
      % (len(ideals), dict(sorted(Counter(len(I) for I in ideals).items()))))
quot_rows = []
for I in ideals:
    dI = len(I)
    if dI == 0 or dI == n: continue
    qm, reps, R, piv = gf.quotient_mult(A, I, p)
    assert identity_vector(qm) is not None
    inf = mol(qm)
    quot_rows.append((dI, inf))
    assert inf['zpd'] and inf['defect'] == 0
print("[C] proper quotients of A: %d, all zpd and Def=0; dims: %s"
      % (len(quot_rows), sorted(x[1]['dim'] for x in quot_rows)))
print("    (ideal_dim, quot_dim, dimZ, dimJ, dimK, defect):",
      sorted((dI, x['dim'], x['dimZ'], x['dimJ'], x['dimK'], x['defect']) for dI, x in quot_rows))

# All subalgebras and unital subalgebras
subalgs = []
for basis in gf.enumerate_subspaces(n, p):
    R, piv = gf.rref(list(basis), n, p)
    d = len(R)
    if d == 0: continue
    if not is_subalgebra(A, R): continue
    sm, RR, pv = gf.algebra_from_basis_subspace(A, R, p)
    assert sm is not None
    subalgs.append((RR, sm))
assert len(subalgs) == 300
unital_sub = []
for R, sm in subalgs:
    if identity_vector(sm) is not None:
        unital_sub.append((R, sm))
assert len(unital_sub) == 156
bad_unital = []
proper_zpd_unital = []
nonu_sub_zpd_pos = []
for R, sm in subalgs:
    d = len(R)
    inf = mol(sm)
    if identity_vector(sm) is not None:
        if d == n:
            continue
        if inf['zpd']:
            if inf['defect'] > 0: bad_unital.append((d, inf))
            else: proper_zpd_unital.append((d, inf))
    else:
        if inf['zpd'] and inf['defect'] > 0:
            nonu_sub_zpd_pos.append((d, inf))
assert bad_unital == []
assert len(nonu_sub_zpd_pos) == 2
assert all(d == 5 and inf['rankmu'] == 5 and inf['dimZ'] == 20 and
           inf['dimJ'] == 16 and inf['dimK'] == 17 and inf['defect'] == 1
           for d, inf in nonu_sub_zpd_pos)
print("[D] all 56632 subspaces: 300 nonzero subalgebras, 156 unital; the only unital zpd subalgebra with Def>0 is A itself")
print("    proper unital zpd subalgebra dimensions:",
      sorted(Counter(d for d, inf in proper_zpd_unital).items()), "(all Def=0)")
print("    nonunital subalgebras with zpd Def>0: 2 labelled copies of a 5-dim ideal (rankmu=5, dimZ=20, dimJ=16, dimK=17, Def=1)")

# Judge witness: one explicit 5-dimensional nonunital two-sided ideal R
Rjudge = [
    [1, 0, 0, 0, 0, 1],
    [0, 1, 0, 0, 0, 2],
    [0, 0, 1, 0, 0, 2],
    [0, 0, 0, 1, 0, 1],
    [0, 0, 0, 0, 1, 1],
]
assert gf.is_ideal(A, Rjudge, p)
smR, RRj, pvj = gf.algebra_from_basis_subspace(A, Rjudge, p)
assert smR is not None and identity_vector(smR) is None
infoR = mol(smR)
assert (infoR['dim'], infoR['rankmu'], infoR['dimZ'], infoR['dimJ'], infoR['dimK'],
        infoR['defect'], infoR['zpd']) == (5, 5, 20, 16, 17, 1, True)
print("[D2] judge witness R (dim5 nonunital ideal): rankmu=5 dimZ=20 dimJ=16 dimK=17 Def=1 zpd=yes identity=None")

# A 4-dimensional nonunital zpd Def=2 quotient R/I of the judge ideal
I_R = ((1, 2, 2, 1, 1),)
assert gf.is_ideal(smR, I_R, p)
qR, repsR, IRj, pivj = gf.quotient_mult(smR, I_R, p)
assert identity_vector(qR) is None
infoQ = mol(qR)
assert (infoQ['dim'], infoQ['rankmu'], infoQ['dimZ'], infoQ['dimJ'], infoQ['dimK'],
        infoQ['defect'], infoQ['zpd']) == (4, 4, 12, 7, 9, 2, True)
print("[D3] R/I (dim4 nonunital, no identity): rankmu=4 dimZ=12 dimJ=7 dimK=9 Def=2 zpd=yes")

# All sections: quotients of all subalgebras
tables = {}
quotient_keys = set()
def add_table(am, tag):
    k = table_key(am)
    if k not in tables: tables[k] = (am, tag)

for R, sm in subalgs:
    add_table(sm, 'subalg')
    d = len(R)
    for Ib in gf.enumerate_subspaces(d, p):
        di = len(Ib)
        if di == 0 or di == d: continue
        if not gf.is_ideal(sm, Ib, p): continue
        q, _, _, _ = gf.quotient_mult(sm, Ib, p)
        add_table(q, 'section quotient')
        quotient_keys.add(table_key(q))
assert len(tables) == 318
q_unital = []
q_nonunital = []
for k in quotient_keys:
    am, tag = tables[k]
    inf = mol(am)
    if identity_vector(am) is not None:
        q_unital.append((len(am), inf))
    else:
        q_nonunital.append((len(am), inf))
q_zpd = [(d, inf) for d, inf in q_unital if inf['zpd']]
q_nonu_zpd_pos = [(d, inf) for d, inf in q_nonunital if inf['zpd'] and inf['defect'] > 0]
assert len(quotient_keys) == 216
assert len(q_unital) == 141
assert len(q_zpd) == 40
assert all(inf['defect'] == 0 for d, inf in q_zpd)
assert len(q_nonu_zpd_pos) == 2
assert all(d == 4 and inf['rankmu'] == 4 and inf['dimZ'] == 12 and
           inf['dimJ'] == 7 and inf['dimK'] == 9 and inf['defect'] == 2
           for d, inf in q_nonu_zpd_pos)
print("    quotient-only unique tables: %d; unital %d (zpd %d all Def=0); nonunital %d (zpd Def>0: %d tables, all dim4 Def=2)"
      % (len(quotient_keys), len(q_unital), len(q_zpd), len(q_nonunital), len(q_nonu_zpd_pos)))
print("    unital zpd quotient (dim,Def) dist %s"
      % sorted(Counter((d, inf['defect']) for d, inf in q_zpd).items()))

keyA = table_key(A)
proper_unital = []
proper_nonunital = []
proper_zpd_all = []
proper_zpd_pos = []
for k, (am, tag) in tables.items():
    if k == keyA: continue
    inf = mol(am)
    d = len(am)
    is_unital = identity_vector(am) is not None
    if is_unital: proper_unital.append((d, inf))
    else: proper_nonunital.append((d, inf))
    if inf['zpd']:
        proper_zpd_all.append((d, inf, is_unital))
        if inf['defect'] > 0:
            proper_zpd_pos.append((d, inf, is_unital))
assert all(not is_u for d, inf, is_u in proper_zpd_pos)
assert all(inf['defect'] == 0 for d, inf, is_u in proper_zpd_all if is_u)
assert sorted((d, inf['defect']) for d, inf, is_u in proper_zpd_pos) == [(4, 2), (4, 2), (5, 1), (5, 1)]
print("[E] proper section/subalgebra tables: %d (union; %d incl. A); unital %d, nonunital %d; zpd total %d, of which Def>0: %d nonunital (two dim4 Def=2, two dim5 Def=1)"
      % (len(tables) - 1, len(tables), len(proper_unital), len(proper_nonunital),
         len(proper_zpd_all), len(proper_zpd_pos)))
print("    proper unital zpd (dim,Def) dist:",
      sorted(Counter((d, inf['defect']) for d, inf, is_u in proper_zpd_all if is_u).items()))
print("    proper nonunital zpd Def>0 (dim,Def,rankmu,dimZ,dimJ,dimK) dist:",
      sorted(Counter((d, inf['defect'], inf['rankmu'], inf['dimZ'], inf['dimJ'], inf['dimK'])
                     for d, inf, is_u in proper_zpd_pos).items()))

# Unitizations of all nonunital tables (all dimensions up to 6)
cnt_unit = 0
unit_zpd_pos = []
unit_small_bad = []
for k, (am, tag) in tables.items():
    if identity_vector(am) is None:
        um = unitize(am)
        cnt_unit += 1
        inf = mol(um)
        if inf['zpd'] and inf['defect'] > 0:
            unit_zpd_pos.append((len(am), inf))
            if len(um) <= 5:
                unit_small_bad.append((len(um), inf))
assert unit_small_bad == []
assert len(unit_zpd_pos) == 2
assert all(od == 5 and inf['dim'] == 6 and inf['rankmu'] == 6 and inf['dimZ'] == 30 and
           inf['dimJ'] == 26 and inf['dimK'] == 27 and inf['defect'] == 1
           for od, inf in unit_zpd_pos)
print("[F] unitizations of %d nonunital section tables: no unitization of dim<=5 is zpd Def>0; exactly 2 zpd Def>0 unitizations, both dim6 (unitizations of the two dim5 kernels of characters; dims 6,30,26,27, Def=1, both isomorphic to A)"
      % cnt_unit)

# C4 identification of the unique 4-dim zpd quotient A/J^2
I2 = ((1, 0, 0, 1, 1, 0), (0, 1, 1, 0, 0, 1))
assert len(I2) == 2 and gf.is_ideal(A, I2, p)
qm, reps, R, piv = gf.quotient_mult(A, I2, p)
inf4 = mol(qm)
assert (inf4['dimZ'], inf4['dimJ'], inf4['dimK'], inf4['defect'], inf4['zpd']) == (12, 10, 10, 0, True)
# Adapted basis in quotient coordinates: e0, e1, alpha, beta
B = [[0, 0, 2, 1], [0, 2, 0, 2], [1, 1, 2, 2], [1, 2, 1, 2]]
# multiplication in quotient coordinates
def qmul(u, v):
    return gf.mult_of_vectors(qm, u, v, p)
# Verify BW basis is a basis and table equals C4 on e0,e1,alpha,beta
assert gf.rank(B, 4, p) == 4
# C4 expected products: e0e0=e0, e1e1=e1, e0*alpha=alpha*e1=alpha, e1*beta=beta*e0=beta, others 0
E0, E1, AL, BE = B
checks = [
    (qmul(E0, E0), E0), (qmul(E1, E1), E1),
    (qmul(E0, AL), AL), (qmul(AL, E1), AL),
    (qmul(E1, BE), BE), (qmul(BE, E0), BE),
]
for got, want in checks:
    assert got == want
for i in range(4):
    for j in range(4):
        if (i, j) in [(0,0),(1,1),(0,2),(2,1),(1,3),(3,0)]:
            continue
        assert qmul(B[i], B[j]) == [0, 0, 0, 0]
print("[G] A/J^2 is the 4-dim cyclic rad-square-zero algebra C_4 (basis e0,e1,alpha,beta verified)")
print("=== ALL DESCENT CHECKS PASSED ===")
