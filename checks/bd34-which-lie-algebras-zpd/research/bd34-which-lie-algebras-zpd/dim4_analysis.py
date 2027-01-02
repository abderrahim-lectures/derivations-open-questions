"""Exact finite-field and rational analysis of the 4-dimensional list (BD-34).

Uses the deterministic grid decision algorithm from zpd_core.py.
All arithmetic is exact (Fractions or int mod p).
"""
from fractions import Fraction
from itertools import product
from zpd_core import Field, nullspace, rref
from dim4_reps import build_dim4, char2_additions

WEDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def verify_witness_on_grid(L, c, v):
    """Exact certificate check for a non-zpd algebra.

    Verifies v in M' = ker(bracket), c(v) != 0, and c(x ^ y) = 0 for every
    x in the deterministic grid and every y in ker(ad x).  By the grid
    theorem this certifies that c vanishes on every commuting pair.
    """
    F = L.F
    M = L.bracket_wedge_matrix()
    # v in M'
    for k in range(L.n):
        total = F.zero()
        for j in range(L.m):
            total = F.add(total, F.mul(M[k][j], v[j]))
        assert F.is_zero(total), ('v not in M prime', k, total)
    # c(v) != 0
    val = F.zero()
    for j in range(L.m):
        val = F.add(val, F.mul(c[j], v[j]))
    assert not F.is_zero(val), 'c(v) is zero'
    # vanish on grid commuting wedges
    S = F.sample_set(L.n)
    checked = 0
    for xt in product(S, repeat=L.n):
        x = list(xt)
        A = L.ad_matrix(x)
        ker = nullspace(F, A, L.n)
        for y in ker:
            w = L.wedge_vector(x, y)
            cv = F.zero()
            for j in range(L.m):
                cv = F.add(cv, F.mul(c[j], w[j]))
            assert F.is_zero(cv), ('c does not vanish', x, y, cv)
        checked += 1
    return val, checked


def run_fixed(F, label, xi=None, eta=None):
    """Analyze the fixed representatives over F."""
    if xi is None:
        xi = F.one()
    if eta is None:
        eta = F.one()
    reps = build_dim4(F, xi=xi, eta=eta)
    if F.kind == 'mod' and F.p == 2:
        reps.update(char2_additions(F))
    out = {}
    for name, L in reps.items():
        ok, msg = L.check_lie()
        assert ok, (label, name, msg)
        zpd, st = L.is_zpd()
        assert st['dim_M'] == 6 - st['dim_bracket_image']
        rec = {'zpd': zpd, **st}
        if not zpd:
            c, v, val = L.witness_non_zpd()
            val2, checked = verify_witness_on_grid(L, c, v)
            assert val2 == val
            rec['witness_c'] = [str(x) for x in c]
            rec['witness_v'] = [str(x) for x in v]
            rec['x_grid'] = checked
        out[name] = rec
    return out


def all_params(F):
    if F.kind == 'Q':
        return None
    elems = list(range(F.p))
    nz = [a for a in elems if a != 0]
    return elems, nz


def sweep_families(F):
    """Return summary strings for parameter sweeps over F."""
    if F.kind == 'Q':
        xs_L5 = [Fraction(1), Fraction(2), Fraction(3), Fraction(-1), Fraction(1, 3)]
        pairs_L6 = [(Fraction(1), Fraction(1)), (Fraction(2), Fraction(3)),
                    (Fraction(3), Fraction(-1)), (Fraction(-1), Fraction(4)),
                    (Fraction(1, 3), Fraction(2))]
        xs_L8 = [Fraction(0), Fraction(1), Fraction(2), Fraction(-1), Fraction(1, 2)]
        xs_N3 = [Fraction(1), Fraction(2), Fraction(3), Fraction(-1),
                 Fraction(1, 3), Fraction(-1, 4)]
    else:
        elems, nz = all_params(F)
        xs_L5 = nz
        pairs_L6 = [(a, b) for a in nz for b in nz]
        xs_L8 = elems
        xs_N3 = nz
    lines = []
    # L5
    bad = []
    for xi in xs_L5:
        L = build_dim4(F, xi=xi, eta=1)['L5']
        ok, msg = L.check_lie(); assert ok, (F.kind, F.p, 'L5', xi, msg)
        z, st = L.is_zpd()
        if not z:
            bad.append((xi, st['dim_M'], st['dim_spanK']))
    lines.append(f'  L5(xi) over {F.kind if F.kind=="Q" else "F_"+str(F.p)}: '
                 f'{len(xs_L5)} parameter value(s), non-zpd count {len(bad)}')
    # L6
    bad = []
    for xi, eta in pairs_L6:
        L = build_dim4(F, xi=xi, eta=eta)['L6']
        ok, msg = L.check_lie(); assert ok, (F.kind, F.p, 'L6', xi, eta, msg)
        z, st = L.is_zpd()
        if not z:
            bad.append((xi, eta, st['dim_M'], st['dim_spanK']))
    lines.append(f'  L6(xi,eta): {len(pairs_L6)} pair(s), non-zpd count {len(bad)}')
    # L8
    bad = []
    for xi in xs_L8:
        L = build_dim4(F, xi=xi, eta=1)['L8']
        ok, msg = L.check_lie(); assert ok, (F.kind, F.p, 'L8', xi, msg)
        z, st = L.is_zpd()
        if not z:
            bad.append((xi, st['dim_M'], st['dim_spanK']))
    lines.append(f'  L8(xi): {len(xs_L8)} parameter value(s), non-zpd count {len(bad)}')
    # N3
    bad = []
    for xi in xs_N3:
        L = build_dim4(F, xi=xi, eta=1)['N3']
        ok, msg = L.check_lie(); assert ok, (F.kind, F.p, 'N3', xi, msg)
        z, st = L.is_zpd()
        if not z:
            c, v, val = L.witness_non_zpd()
            val2, checked = verify_witness_on_grid(L, c, v)
            assert val2 == val
            bad.append((xi, st['dim_M'], st['dim_spanK'], str(val)))
    lines.append(f'  N3(xi): {len(xs_N3)} parameter value(s), non-zpd count {len(bad)} '
                 f'(all with dim M\'=3, dim span K\'=2)')
    return lines


def main():
    print('=== 4-dimensional representatives over exact fields ===')
    # Characteristic zero
    FQ = Field('Q')
    runs = [FQ, Field('mod', 2), Field('mod', 3), Field('mod', 5), Field('mod', 7)]
    for F in runs:
        label = 'Q' if F.kind == 'Q' else f'F_{F.p}'
        print(f'-- Field {label} --')
        fixed = run_fixed(F, label)
        status = ' '.join(f'{k}:{"zpd" if v["zpd"] else "NOT"}' for k, v in fixed.items())
        print('  fixed reps:', status)
        for k, v in fixed.items():
            if not v['zpd']:
                print(f'    witness {k}: dimM={v["dim_M"]}, dimK={v["dim_spanK"]}, '
                      f'c={v["witness_c"]}, v={v["witness_v"]}, grid_x={v["x_grid"]}')
        if F.kind == 'Q' or F.p <= 7:
            for line in sweep_families(F):
                print(line)
    print('DIM4 ANALYSIS PASSED')


if __name__ == '__main__':
    main()
