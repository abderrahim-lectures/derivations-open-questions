#!/usr/bin/env python3
"""Exact deterministic census of all additive (F_2-linear) pairs f,g on
R = M_2(F_2) satisfying the multiplicative equation f(x) g(y) = f(x y).

There are 16^4 = 65536 additive maps M_2(F_2) -> M_2(F_2). For each f the
condition is a linear system (64 scalar equations over F_2, 16 unknowns
g(e_11),g(e_12),g(e_21),g(e_22)) because multiplication is bilinear and
checking the 4x4 pairs of matrix units suffices. We solve each system exactly
by Gaussian elimination over F_2, count all g, and verify the unit-endpoint
prediction f = F psi, g = psi (F in GL_2(F_2), psi unital multiplicative
additive) exactly: |GL_2(F_2)| * #endomorphisms = 6 * 6 = 36.
"""
import json
from collections import Counter

# 2x2 matrices over F_2 encoded bit0=a,bit1=b,bit2=c,bit3=d for [[a,b],[c,d]]
def matmul(x, y):
    a = x & 1; b = (x >> 1) & 1; c = (x >> 2) & 1; d = (x >> 3) & 1
    e = y & 1; f = (y >> 1) & 1; g = (y >> 2) & 1; h = (y >> 3) & 1
    r00 = (a & e) ^ (b & g)
    r01 = (a & f) ^ (b & h)
    r10 = (c & e) ^ (d & g)
    r11 = (c & f) ^ (d & h)
    return r00 | (r01 << 1) | (r10 << 2) | (r11 << 3)

def matadd(x, y): return x ^ y

MUL = [[matmul(x, y) for y in range(16)] for x in range(16)]
ONE = 1 | 8  # identity matrix [[1,0],[0,1]]
BASIS = [1, 2, 4, 8]  # e11, e12, e21, e22

# sanity checks for matrix ring
for x in range(16):
    assert MUL[x][ONE] == x and MUL[ONE][x] == x
for x in range(16):
    for y in range(16):
        for z in range(16):
            assert MUL[MUL[x][y]][z] == MUL[x][MUL[y][z]]

def is_unit(x):
    return any(MUL[x][y] == ONE and MUL[y][x] == ONE for y in range(16))
UNITS = [x for x in range(16) if is_unit(x)]
assert len(UNITS) == 6

# linear functionals: for each fixed A, output bit b of A*v as parity mask of v bits
MASK = [[0]*4 for _ in range(16)]
for A in range(16):
    for b in range(4):
        m = 0
        for t in range(4):
            v = 1 << t
            if (MUL[A][v] >> b) & 1:
                m |= 1 << t
        MASK[A][b] = m

# basis product indices: e_i * e_j is 0 or a basis matrix; store matrix value
BASIS_PROD = [[MUL[BASIS[i]][BASIS[j]] for j in range(4)] for i in range(4)]

def extend_map(imgs):
    """imgs = images of BASIS [1,2,4,8]; return table of length16."""
    tab = [0]*16
    for x in range(16):
        v = 0
        for i, b in enumerate(BASIS):
            if x & b:
                v ^= imgs[i]
        tab[x] = v
    return tuple(tab)

def f_value(imgs, x):
    v = 0
    for i, b in enumerate(BASIS):
        if x & b:
            v ^= imgs[i]
    return v

def solve_g(imgs):
    """Return (consistent, dimension, sorted list(check only first few?)) of
    solution space for g given f images."""
    # build equations rows: 16 unknowns = g(e11),g(e12),g(e21),g(e22), each 4 bits
    piv = [0]*16  # pivot row per coefficient bit, includes RHS at bit16
    rank = 0
    f_vals = {}
    for i in range(4):
        fx = imgs[i]
        for j in range(4):
            prod = BASIS_PROD[i][j]
            rhs_mat = f_value(imgs, prod) if prod != 0 else 0
            offset = 4*j
            for b in range(4):
                m = MASK[fx][b]
                rhs = (rhs_mat >> b) & 1
                row = (m << offset) | (rhs << 16)
                # Gaussian reduce over coefficient bits 15..0
                r = row
                red = False
                for p in range(15, -1, -1):
                    if (r >> p) & 1:
                        if piv[p]:
                            r ^= piv[p]
                        else:
                            piv[p] = r
                            rank += 1
                            red = True
                            break
                if not red:
                    if (r >> 16) & 1:
                        return False, None
    return True, 16 - rank

def unital_multiplicative_endos():
    res = []
    for a in range(16):
     for b in range(16):
      for c in range(16):
       for d in range(16):
        imgs = (a, b, c, d)
        if f_value(imgs, ONE) != ONE:
            continue
        ok = True
        for i in range(4):
            for j in range(4):
                if f_value(imgs, BASIS_PROD[i][j]) != MUL[imgs[i]][imgs[j]]:
                    ok = False; break
            if not ok: break
        if ok:
            res.append(imgs)
    return res

def main():
    endos = unital_multiplicative_endos()
    # predicted unit-endpoint solutions f=F psi, g=psi
    predicted_unit_pairs = set()
    for F in UNITS:
        for psi in endos:
            f = tuple(MUL[F][psi[i]] for i in range(4))
            predicted_unit_pairs.add((f, psi))
    total = 0
    dim_hist = Counter()
    by_F_class = {"zero": [0, 0], "invertible": [0, 0], "singular_nonzero": [0, 0]}
    unit_F_predicted_count_from_f = 0
    unit_F_predicted_set = set()
    zero_f_solutions = None
    singular_examples = []
    # loop over all 65536 additive f
    for a in range(16):
     for b in range(16):
      for c in range(16):
       for d in range(16):
        imgs = (a, b, c, d)
        F = f_value(imgs, ONE)
        ok, dim = solve_g(imgs)
        if not ok:
            continue
        n = 1 << dim
        total += n
        dim_hist[dim] += 1
        cls = "zero" if F == 0 else ("invertible" if F in UNITS else "singular_nonzero")
        by_F_class[cls][0] += 1
        by_F_class[cls][1] += n
        if cls == "zero":
            # note: f=0 iff all images zero; F=0 does not imply f=0! Handle separately
            pass
        if imgs == (0,0,0,0):
            zero_f_solutions = n
        if cls == "invertible":
            unit_F_predicted_count_from_f += 1
            unit_F_predicted_set.add((imgs, dim))
            # for F unit, unique g expected: dim==0
            assert dim == 0, (imgs, dim)
        elif cls == "singular_nonzero" and len(singular_examples) < 5:
            singular_examples.append({"f_imgs": list(imgs), "F": F, "dim_g_solutions": dim,
                                      "num_g": n})
    # For F unit, predicted parameter pairs (F,psi): number of f = 6*6 =36
    # and each f has unique g=psi. Check bijection with predicted_unit_pairs.
    predicted_f_unit = {f for (f, psi) in predicted_unit_pairs}
    actual_f_unit = set()
    # reconstruct f images for F unit from loop? recompute quick
    for a in range(16):
     for b in range(16):
      for c in range(16):
       for d in range(16):
        imgs=(a,b,c,d)
        if f_value(imgs,ONE) in UNITS:
            ok,dim=solve_g(imgs)
            if ok:
                actual_f_unit.add(imgs)
    out = {
        "ring": "M_2(F_2)",
        "num_additive_maps": 65536,
        "num_units": len(UNITS),
        "num_unital_multiplicative_endos": len(endos),
        "endos": [list(e) for e in endos],
        "total_solution_pairs": total,
        "histogram_by_dim_solution_space": {str(k): v for k, v in sorted(dim_hist.items())},
        "by_F_class": {k: {"num_f": v[0], "num_pairs": v[1]} for k, v in by_F_class.items()},
        "zero_f_solution_count": zero_f_solutions,
        "predicted_F_unit_solution_pairs": len(predicted_unit_pairs),
        "actual_F_unit_f_count": len(actual_f_unit),
        "predicted_F_unit_f_count": len(predicted_f_unit),
        "F_unit_f_sets_equal": actual_f_unit == predicted_f_unit,
        "singular_examples": singular_examples,
    }
    print(json.dumps(out, indent=2))
    with open("certificates/census_M2F2_Eprod.json", "w") as fh:
        json.dump(out, fh, indent=2)
    assert zero_f_solutions == 65536
    assert out["F_unit_f_sets_equal"]
    assert len(predicted_unit_pairs) == 36
    assert out["actual_F_unit_f_count"] == 36
    print("ALL ASSERTIONS PASSED")

if __name__ == "__main__":
    main()
