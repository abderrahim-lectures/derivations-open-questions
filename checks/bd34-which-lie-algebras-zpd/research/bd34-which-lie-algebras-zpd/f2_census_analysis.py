"""Analyze the complete census of 4-dimensional Lie algebras over F_2 (BD-34).

Reads orbit representatives produced by f2_census.cpp, rebuilds every Lie
algebra, decides zpd by the deterministic grid algorithm, verifies exact
certificates exhaustively over all 16x16 pairs, identifies the named types,
and writes results/bd34-f2-dim4-census.json.
"""
import json
import sys
from itertools import product
from zpd_core import Field, LieAlgebra, nullspace, rref
from dim4_reps import build_dim4, char2_additions

PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def algebra_from_code(code):
    F = Field('mod', 2)
    n = 4
    B = [[[0] * n for _ in range(n)] for _ in range(n)]
    for idx, (i, j) in enumerate(PAIRS):
        v = (code >> (4 * idx)) & 15
        vec = [(v >> k) & 1 for k in range(n)]
        B[i][j] = vec
        B[j][i] = list(vec)
    return LieAlgebra(F, n, B, f'F2-{code}')


def code_from_algebra(L):
    code = 0
    for idx, (i, j) in enumerate(PAIRS):
        v = 0
        for k in range(4):
            if int(L.brackets[i][j][k]) % 2:
                v |= 1 << k
        code |= v << (4 * idx)
    return code


def derived_dim(L):
    rows = []
    for i in range(4):
        for j in range(i + 1, 4):
            rows.append(list(L.brackets[i][j]))
    return len(rref(L.F, rows, 4)[1])


def center_dim(L):
    rows = []
    for j in range(4):
        for k in range(4):
            rows.append([L.brackets[i][j][k] for i in range(4)])
    return len(nullspace(L.F, rows, 4))


def subspace_span(L, vectors):
    A, piv = rref(L.F, vectors, 4)
    return A[:len(piv)]


def lower_central_step(L, U):
    """Return span of [L, U] for U given as a basis list."""
    rows = []
    for u in U:
        for j in range(4):
            ej = [1 if k == j else 0 for k in range(4)]
            rows.append([int(x) % 2 for x in L.bracket(u, ej)])
    return subspace_span(L, rows)


def nilpotency_class(L):
    U = [[1 if i == k else 0 for i in range(4)] for k in range(4)]
    c = 1
    for _ in range(1, 6):
        V = lower_central_step(L, U)
        if not V:
            return c
        c += 1
        U = V
    return None  # not nilpotent


def solvable(L):
    U = [[1 if i == k else 0 for i in range(4)] for k in range(4)]
    for _ in range(6):
        rows = []
        for i in range(len(U)):
            for j in range(i + 1, len(U)):
                rows.append([int(x) % 2 for x in L.bracket(U[i], U[j])])
        V = subspace_span(L, rows)
        if not V:
            return True
        U = V
    return False


def enumerate_gl4_f2():
    """All 20160 invertible 4x4 matrices over F_2 and their action on the
    24-bit bracket code (as in f2_census.cpp)."""
    gs = []
    for a in range(16):
        for b in range(16):
            for c in range(16):
                for d in range(16):
                    cols = [a, b, c, d]
                    basis = []
                    for col in cols:
                        v = col
                        for bb in basis:
                            p = bb.bit_length() - 1
                            if (v >> p) & 1:
                                v ^= bb
                        if v:
                            basis.append(v)
                    if len(basis) != 4:
                        continue
                    Lmap = [0] * 16
                    for v in range(16):
                        out = 0
                        for i in range(4):
                            if (v >> i) & 1:
                                out ^= cols[i]
                        Lmap[v] = out
                    inv = [0] * 4
                    for i in range(4):
                        for v in range(16):
                            if Lmap[v] == (1 << i):
                                inv[i] = v
                                break
                    masks = []
                    for q, (i, j) in enumerate(PAIRS):
                        u = inv[i]; v = inv[j]; mask = 0
                        for p1, (aa, bb) in enumerate(PAIRS):
                            coeff = (((u >> aa) & 1) * ((v >> bb) & 1)) ^ \
                                    (((u >> bb) & 1) * ((v >> aa) & 1))
                            if coeff:
                                mask |= 1 << p1
                        masks.append(mask)
                    gs.append((Lmap, masks))
    return gs


def transform_code(code, Lmap, masks):
    out = 0
    for q, m in enumerate(masks):
        val = 0
        for p1 in range(6):
            if (m >> p1) & 1:
                bp = (code >> (4 * p1)) & 15
                val ^= Lmap[bp]
        out |= val << (4 * q)
    return out


def named_map(rep_set):
    """Map orbit representatives to names of the representatives in dim4_reps."""
    F = Field('mod', 2)
    named = build_dim4(F, xi=1, eta=1)
    named.update(char2_additions(F))
    gs = enumerate_gl4_f2()
    result = {}
    for name, L in named.items():
        code = code_from_algebra(L)
        found = None
        for Lmap, masks in gs:
            t = transform_code(code, Lmap, masks)
            if t in rep_set:
                found = t
                break
        assert found is not None, (name, code)
        result.setdefault(found, []).append(name)
    return result


def verify_full_witness(L, c, v):
    """Exhaustive F_2 verification over all ordered pairs (16 x 16)."""
    F = L.F
    M = L.bracket_wedge_matrix()
    for k in range(4):
        val = 0
        for j in range(6):
            val ^= M[k][j] * v[j]
        assert val == 0, 'v not in M prime'
    cv = 0
    for j in range(6):
        cv ^= c[j] * v[j]
    assert cv == 1, 'c(v) != 1'
    elems = [[(a >> i) & 1 for i in range(4)] for a in range(16)]
    comm = 0
    for x in elems:
        for y in elems:
            br = L.bracket(x, y)
            if all(t == 0 for t in br):
                w = L.wedge_vector(x, y)
                val = 0
                for j in range(6):
                    val ^= c[j] * w[j]
                assert val == 0, ('witness fails on commuting pair', x, y)
                comm += 1
    return comm, cv


def main():
    if len(sys.argv) < 3:
        print('usage: f2_census_analysis.py ORBITS_FILE OUT_JSON')
        sys.exit(2)
    orb_path, json_path = sys.argv[1], sys.argv[2]
    orbits = []
    for line in open(orb_path):
        if line.strip():
            rep, size = map(int, line.split())
            orbits.append((rep, size))
    rep_set = {rep for rep, _ in orbits}
    names = named_map(rep_set)
    rows = []
    total_orbit_size = 0
    n_zpd = 0
    n_nilpotent = 0
    n_solvable = 0
    for rep, size in sorted(orbits):
        L = algebra_from_code(rep)
        ok, msg = L.check_lie()
        assert ok, (rep, msg)
        zpd, st = L.is_zpd()
        dd = derived_dim(L)
        cd = center_dim(L)
        nclass = nilpotency_class(L)
        solv = solvable(L)
        rec = {
            'orbit_rep_code': rep,
            'orbit_size': size,
            'dim_derived': dd,
            'dim_center': cd,
            'dim_M_prime': st['dim_M'],
            'dim_span_K_prime': st['dim_spanK'],
            'zpd': zpd,
            'nilpotency_class': nclass,
            'solvable': solv,
            'names': names.get(rep, []),
        }
        if not zpd:
            c, v, val = L.witness_non_zpd()
            comm, cv = verify_full_witness(L, c, v)
            rec['certificate'] = {
                'phi': [int(x) for x in c],
                'omega': [int(x) for x in v],
                'phi_omega': int(cv),
                'commuting_ordered_pairs_checked': comm,
            }
        else:
            n_zpd += 1
        if nclass is not None:
            n_nilpotent += 1
        if solv:
            n_solvable += 1
        total_orbit_size += size
        rows.append(rec)

    # Consistency: orbit sizes sum to the number of Lie tables (34336).
    assert total_orbit_size == 34336, total_orbit_size
    assert len(rows) == 23, len(rows)

    data = {
        'field': 2,
        'dimension': 4,
        'alternating_tables': 1 << 24,
        'jacobi_survivors': 34336,
        'gl4_order': 20160,
        'isomorphism_classes': len(rows),
        'sum_orbit_sizes': total_orbit_size,
        'zpd_classes': n_zpd,
        'non_zpd_classes': len(rows) - n_zpd,
        'nilpotent_classes': n_nilpotent,
        'solvable_classes': n_solvable,
        'classes': rows,
    }
    with open(json_path, 'w') as f:
        json.dump(data, f, indent=2, sort_keys=True)
        f.write('\n')

    print('=== Complete census of 4-dimensional Lie algebras over F_2 ===')
    print(f'all alternating tables: {1<<24}; Jacobi survivors: 34336; '
          f'GL_4(F_2) order: 20160')
    print(f'orbits: {len(rows)}; sum of orbit sizes: {total_orbit_size}; '
          f'zpd: {n_zpd}; non-zpd: {len(rows)-n_zpd}; '
          f'nilpotent classes: {n_nilpotent}; solvable classes: {n_solvable}')
    print('orbit_rep  size   dimDer dimZ nilClass solvable zpd    names')
    for rec in rows:
        nm = ','.join(rec['names']) if rec['names'] else '--'
        print(f"{rec['orbit_rep_code']:8d} {rec['orbit_size']:6d} "
              f"{rec['dim_derived']:6d} {rec['dim_center']:4d} "
              f"{str(rec['nilpotency_class']):8s} {str(rec['solvable']):8s} "
              f"{str(rec['zpd']):6s} {nm}")
        if 'certificate' in rec:
            cert = rec['certificate']
            print(f"    certificate phi={cert['phi']} omega={cert['omega']} "
                  f"phi(omega)={cert['phi_omega']} "
                  f"checked commuting pairs={cert['commuting_ordered_pairs_checked']}")
    print('Non-zpd classes:',
          ', '.join(f"{rec['orbit_rep_code']}({','.join(rec['names'])})"
                    for rec in rows if not rec['zpd']))
    print(f'JSON written to {json_path}')
    print('F2 CENSUS ANALYSIS PASSED')


if __name__ == '__main__':
    main()
