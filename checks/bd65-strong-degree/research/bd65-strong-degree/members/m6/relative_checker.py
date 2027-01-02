#!/usr/bin/env python3
"""Exact relative strong-degree checks over F_2 (no floating point/randomness).

Checks:
  * all unital subrings R of M_2(F_2), all t in M_2(F_2);
  * the pair R = T_3(F_2) inside Q = M_3(F_2), all 512 t;
  * the degree-2 commutator criterion [t,R] and the degree>=3 obstruction.
"""

from collections import Counter, defaultdict

# ----------------------------------------------------------------------
# F_2 matrix arithmetic; a matrix is a row-major bit mask of n*n bits.
# ----------------------------------------------------------------------

def mat_from_rows(rows, n):
    x = 0
    for i in range(n):
        for j in range(n):
            if (rows[i] >> j) & 1:
                x |= 1 << (i * n + j)
    return x

def to_rows_mask(x, n):
    """Matrix -> tuple of row bit masks (col j is bit j)."""
    return tuple(
        sum(((x >> (i * n + j)) & 1) << j for j in range(n))
        for i in range(n)
    )

def from_rows_mask(rows):
    n = len(rows)
    x = 0
    for i, r in enumerate(rows):
        for j in range(n):
            if (r >> j) & 1:
                x |= 1 << (i * n + j)
    return x

def mat_mul(a, b, n):
    A = to_rows_mask(a, n)
    B = to_rows_mask(b, n)
    out = []
    for ar in A:
        cr = 0
        z = ar
        while z:
            lsb = z & -z
            k = lsb.bit_length() - 1
            cr ^= B[k]
            z ^= lsb
        out.append(cr)
    return from_rows_mask(out)

def identity(n):
    return sum(1 << (i * n + i) for i in range(n))

def one_entry(i, j, n):
    return 1 << (i * n + j)

# ----------------------------------------------------------------------
# F_2 linear algebra on bit masks.
# ----------------------------------------------------------------------

def span_basis(vecs):
    """Reduced-ish row-echelon basis of the F_2 span, as list (vec,pivot)."""
    basis = []
    for z in vecs:
        y = z
        for b, pv in basis:
            if (y >> pv) & 1:
                y ^= b
        if y:
            pv = (y & -y).bit_length() - 1
            basis.append((y, pv))
    return basis

def in_span(basis, target):
    y = target
    for b, pv in basis:
        if (y >> pv) & 1:
            y ^= b
    return y == 0

def f2_solvable(equations):
    """equations: list (coeff_mask, rhs_bit). True iff A c = rhs has a solution."""
    m = 0
    if equations:
        m = max([c.bit_length() for c, _ in equations] + [1])
    piv = {}
    for coeff, rhs in equations:
        z = coeff | ((rhs & 1) << m)
        while True:
            c = z & ((1 << m) - 1)
            if c == 0:
                if (z >> m) & 1:
                    return False
                break
            pv = (c & -c).bit_length() - 1
            if pv in piv:
                z ^= piv[pv]
            else:
                piv[pv] = z
                break
    return True

# ----------------------------------------------------------------------
# M(R) and relative strong degree for Q = M_n(F_2).
# ----------------------------------------------------------------------

def apply_mat_op_to_mat(a, b, x, n):
    return mat_mul(mat_mul(a, x, n), b, n)

def operator_from_flat(flat, N):
    """flat row-major N*N bit list -> tuple of N row masks (output coord -> input mask)."""
    rows = []
    for r in range(N):
        mask = 0
        base = r * N
        for c in range(N):
            if (flat >> base + c) & 1:
                mask |= 1 << c
        rows.append(mask)
    return tuple(rows)

def build_MR_basis(n, R_basis):
    """Return a basis of M(R) as operators on M_n(F_2), each tuple of N input masks."""
    N = n * n
    gens = []
    for a in R_basis:
        for b in R_basis:
            # columns: image of each standard matrix unit
            cols = []
            for e in range(N):
                E = 1 << e
                cols.append(apply_mat_op_to_mat(a, b, E, n))
            # flatten operator matrix rows
            flat = 0
            for r in range(N):
                for c in range(N):
                    if (cols[c] >> r) & 1:
                        flat |= 1 << (r * N + c)
            gens.append(flat)
    # row reduce flattened N*N bit operators
    basis_flat = []
    pivs = []
    for z in gens:
        y = z
        for b, pv in zip(basis_flat, pivs):
            if (y >> pv) & 1:
                y ^= b
        if y:
            pv = (y & -y).bit_length() - 1
            basis_flat.append(y)
            pivs.append(pv)
    return [operator_from_flat(z, N) for z in basis_flat]

def eval_operator(op, x):
    """Apply a tuple-of-row-masks F_2 operator to an N-bit vector."""
    out = 0
    for r, mask in enumerate(op):
        if (mask & x).bit_count() & 1:
            out |= 1 << r
    return out

def exists_separator(k, i, powers, basis_ops, N):
    """Is there E in span(basis_ops) with E(powers[j]) = delta_{ij} * 1?"""
    m = len(basis_ops)
    equations = []
    for j in range(k + 1):
        target = identity_from_N(N) if i == j else 0
        images = [eval_operator(op, powers[j]) for op in basis_ops]
        for r in range(N):
            coeff = 0
            for s in range(m):
                if (images[s] >> r) & 1:
                    coeff |= 1 << s
            equations.append((coeff, (target >> r) & 1))
    return f2_solvable(equations)

def identity_from_N(N):
    # used only for n*n N; recover n by square root
    n = int(N ** 0.5)
    return identity(n)

def relative_sdeg(t, n, R_basis, maxk=None):
    if maxk is None:
        maxk = n
    N = n * n
    basis_ops = build_MR_basis(n, R_basis)
    powers = [identity(n)]
    for _ in range(maxk):
        powers.append(mat_mul(powers[-1], t, n))
    for k in range(maxk + 1):
        ok = all(exists_separator(k, i, powers, basis_ops, N) for i in range(k + 1))
        if not ok:
            return k, basis_ops
    return maxk + 1, basis_ops

def all_elements(n):
    return list(range(1 << (n * n)))

# ----------------------------------------------------------------------
# Enumerate unital subrings of M_2(F_2) and helpers.
# ----------------------------------------------------------------------

def subrings_M2F2():
    n = 2
    Qall = all_elements(n)
    zero = 0
    one = identity(n)
    others = [x for x in Qall if x not in (zero, one)]
    subs = []
    for mask in range(1 << len(others)):
        S = {zero, one}
        for i, x in enumerate(others):
            if (mask >> i) & 1:
                S.add(x)
        if len(S) & (len(S) - 1):  # additive subgroup of F_2^k must have 2-power size
            continue
        ok = True
        for x in S:
            for y in S:
                if (x ^ y) not in S:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        for x in S:
            for y in S:
                if mat_mul(x, y, n) not in S:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            subs.append(frozenset(S))
    return subs

def is_commutative_ring(R, n):
    return all(mat_mul(x, y, n) == mat_mul(y, x, n) for x in R for y in R)

def ring_basis(R):
    return [z for z, pv in span_basis(sorted(R))]

# ----------------------------------------------------------------------
# Commutator modules R[t,R] and [R,t]R over F_2.
# ----------------------------------------------------------------------

def commutator_conditions(t, n, R_basis, power=1):
    """Return (1, t^power in R[t^p,R], 1, t^p in [R,t^p]R)."""
    tp = identity(n)
    for _ in range(power):
        tp = mat_mul(tp, t, n)
    comms = []
    for r in R_basis:
        comms.append(mat_mul(r, tp, n) ^ mat_mul(tp, r, n))
    left_vecs = [mat_mul(r, c, n) for r in R_basis for c in comms]
    right_vecs = [mat_mul(c, r, n) for r in R_basis for c in comms]
    left = span_basis(left_vecs)
    right = span_basis(right_vecs)
    one = identity(n)
    return (
        in_span(left, one), in_span(left, tp),
        in_span(right, one), in_span(right, tp),
    )

def ambient_degree_F2(t, n):
    """Smallest d with 1,t,...,t^d linearly dependent over F_2."""
    vals = [identity(n)]
    cur = identity(n)
    for d in range(1, n + 1):
        cur = mat_mul(cur, t, n)
        vals.append(cur)
        if len(span_basis(vals)) < len(vals):
            return d
    return n

def fmt_mat(x, n):
    rows = to_rows_mask(x, n)
    return "[" + ";".join(format(r, f"0{n}b")[::-1] for r in rows) + "]"

# ----------------------------------------------------------------------
# Main checks.
# ----------------------------------------------------------------------

def main():
    print("== Exact relative strong-degree checks over F_2 ==")

    # ---------- M_2(F_2): all unital subrings ----------
    n = 2
    one = identity(n)
    subs = subrings_M2F2()
    print(f"\n[M_2(F_2)] unital subrings enumerated: {len(subs)}")
    comm_count = 0
    global_hist = Counter()
    criterion_failures = []

    for idx, R in enumerate(subs):
        comm = is_commutative_ring(R, n)
        if comm:
            comm_count += 1
        Rb = ring_basis(R)
        hist = Counter()
        for t in all_elements(n):
            d, _ = relative_sdeg(t, n, Rb, maxk=n)
            hist[d] += 1
            global_hist[d] += 1
            cL = commutator_conditions(t, n, Rb, power=1)
            # Degree-2 criterion: >1 iff 1,t in R[t,R] (equivalently both also in [R,t]R).
            left_ok = cL[0] and cL[1]
            right_ok = cL[2] and cL[3]
            if (d >= 2) != left_ok or left_ok != right_ok:
                criterion_failures.append((idx, t, d, cL))
        typ = "comm" if comm else "noncomm"
        print(f"  R#{idx:02d} size={len(R):2d} {typ:7s} basis_dim={len(Rb)} hist={dict(sorted(hist.items()))}")
        if comm:
            assert hist == {1: 16}, (idx, hist)
        elif len(R) == 8:
            assert hist == {1: 8, 2: 8}, (idx, hist)
            deg1 = {t for t in all_elements(n) if relative_sdeg(t, n, Rb, maxk=n)[0] == 1}
            assert deg1 == set(R), (idx, "degree-1 set is not R")
        else:
            assert len(R) == 16 and hist == {1: 2, 2: 14}, (idx, hist)

    assert len(subs) == 12
    assert comm_count == 8
    assert not criterion_failures, criterion_failures[:3]
    print("  global element histogram over all 12 subrings:", dict(sorted(global_hist.items())))
    print("  degree-2 commutator criterion: ZERO failures on 12*16 = 192 pairs")
    print("  all 8 commutative subrings have s-deg_R(t)=1 for all 16 t")
    print("  each of the 3 noncommutative 8-element subrings (T_2(F_2) copies):")
    print("     s-deg_R(t)=1 exactly for t in R, and =2 for the other 8 matrices")
    print("  full M_2(F_2): s-deg=1 exactly for 0 and I, =2 for the other 14")

    # ---------- T_3(F_2) inside M_3(F_2), all 512 matrices ----------
    n = 3
    N = 9
    one = identity(n)
    T_basis = []
    for i in range(n):
        for j in range(i, n):
            T_basis.append(one_entry(i, j, n))
    R_elems = []
    for mask in range(1 << len(T_basis)):
        z = 0
        for k, b in enumerate(T_basis):
            if (mask >> k) & 1:
                z ^= b
        R_elems.append(z)
    assert len(R_elems) == 64
    R_set = set(R_elems)

    print(f"\n[T_3(F_2) subset M_3(F_2)] |T_3|={len(R_elems)}, |M_3|=512")
    # build M(R) once
    basis_ops = build_MR_basis(n, T_basis)
    print(f"  dim_F2 M(T_3(F_2)) = {len(basis_ops)}")

    hist = Counter()
    inT_hist = Counter()
    outT_hist = Counter()
    c1_failures = []
    lower_hist = defaultdict(Counter)
    examples = {}

    def relative_with_basis(t, maxk=3):
        powers = [one]
        for _ in range(maxk):
            powers.append(mat_mul(powers[-1], t, n))
        for k in range(maxk + 1):
            if not all(exists_separator(k, i, powers, basis_ops, N) for i in range(k + 1)):
                return k
        return maxk + 1

    for t in all_elements(n):
        d = relative_with_basis(t, maxk=3)
        hist[d] += 1
        (inT_hist if t in R_set else outT_hist)[d] += 1
        c1 = commutator_conditions(t, n, T_basis, power=1)
        left_ok = c1[0] and c1[1]
        right_ok = c1[2] and c1[3]
        if (d >= 2) != left_ok or left_ok != right_ok:
            c1_failures.append((t, d, c1))
        # lower-triangular pattern (t21,t31,t32)
        a = (t >> 3) & 1
        b = (t >> 6) & 1
        c = (t >> 7) & 1
        lower_hist[(a, b, c)][d] += 1
        examples.setdefault((d, t in R_set), t)

    assert dict(hist) == {1: 192, 2: 192, 3: 128}, hist
    assert dict(inT_hist) == {1: 64}, inT_hist
    assert dict(outT_hist) == {1: 128, 2: 192, 3: 128}, outT_hist
    assert not c1_failures, c1_failures[:3]

    print("  histogram over all 512 matrices:", dict(sorted(hist.items())))
    print("  inside T_3 (64 matrices):", dict(sorted(inT_hist.items())))
    print("  outside T_3 (448 matrices):", dict(sorted(outT_hist.items())))
    print("  degree-2 commutator criterion: ZERO failures on all 512 matrices")
    print("  lower-triangular pattern (t21,t31,t32) -> degree histogram:")
    for key in sorted(lower_hist):
        print(f"    {key}: {dict(sorted(lower_hist[key].items()))}")

    # C2 wall: necessary conditions for s-deg>2 can hold while s-deg=2, even with ambient degree 3.
    c2_wall = None
    for t in all_elements(n):
        d = relative_with_basis(t, maxk=3)
        if d != 2:
            continue
        t2 = mat_mul(t, t, n)
        c_t = commutator_conditions(t, n, T_basis, power=1)
        c_t2 = commutator_conditions(t, n, T_basis, power=2)
        cond = all(c_t) and all(c_t2)
        adeg = ambient_degree_F2(t, n)
        if cond and adeg == 3:
            c2_wall = (t, d, adeg, t2)
            break
    assert c2_wall is not None
    t, d, adeg, t2 = c2_wall
    print("\n[C2 wall] explicit t = T_3(F_2) pair element of s-deg_R(t)=2, ambient degree 3,")
    print("  satisfying the necessary commutator conditions for powers t and t^2:")
    print(f"  t bits=0x{t:x} matrix={fmt_mat(t, n)}")
    print(f"  t^2 bits=0x{t2:x} matrix={fmt_mat(t2, n)}")
    print(f"  s-deg_R(t)={d}, deg_F2(t)={adeg}")
    print("  (so the level-2 commutator conditions are necessary but NOT sufficient)")

    print("\nALL EXACT RELATIVE CHECKS PASSED")

if __name__ == "__main__":
    main()
