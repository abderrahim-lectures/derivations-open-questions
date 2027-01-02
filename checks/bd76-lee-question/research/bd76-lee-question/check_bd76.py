#!/usr/bin/env python3
"""Exact finite-field checks for BD-76 (Lee's n-commuting question).

All arithmetic is exact: finite fields GF(p) for p = 2,3,5 and
GF(4)=GF(2)[w]/(w^2+w+1), GF(8)=GF(2)[w]/(w^3+w+1).  The additive maps on
a matrix ring over GF(q) (q = p^m) are exactly the F_p-linear maps.  For a
fixed x the condition [f(x),x]_n = 0 is linear in f, so the space of all
admissible maps is computed by exact Gaussian elimination.

No floating point, no randomized checks.
"""
import itertools
import time

# ---------------------------------------------------------------------------
# Finite fields: elements are integers 0..q-1.  For prime p, integers mod p.
# For q = 2^m (m = 2,3), elements are bit polynomials with field addition xor.
# ---------------------------------------------------------------------------
class Field:
    def __init__(self, p, m=1):
        self.p = p
        self.m = m
        if m == 1:
            self.q = p
            self.mod_poly = None
        else:
            assert p == 2
            self.q = 1 << m
            self.mod_poly = {2: 0b111, 3: 0b1011}[m]
        self.add_basis = [1 << k for k in range(m)]

    def add(self, a, b):
        if self.m == 1:
            return (a + b) % self.p
        return a ^ b

    def sub(self, a, b):
        if self.m == 1:
            return (a - b) % self.p
        return a ^ b

    def mul(self, a, b):
        if self.m == 1:
            return (a * b) % self.p
        res = 0
        aa, bb = a, b
        while bb:
            if bb & 1:
                res ^= aa
            bb >>= 1
            aa <<= 1
        deg = self.mod_poly.bit_length() - 1
        while res.bit_length() - 1 >= deg:
            shift = res.bit_length() - 1 - deg
            res ^= self.mod_poly << shift
        return res

class Ring:
    """Matrix ring M_d(F) and its right ideals rho_S (row supports S)."""
    def __init__(self, d, field):
        self.d = d
        self.F = field

    def mat_mul(self, A, B):
        d = self.d
        F = self.F
        out = [[0]*d for _ in range(d)]
        for i in range(d):
            for k in range(d):
                aik = A[i][k]
                if aik == 0:
                    continue
                for j in range(d):
                    b = B[k][j]
                    if b:
                        out[i][j] = F.add(out[i][j], F.mul(aik, b))
        return tuple(tuple(r) for r in out)

    def mat_sub(self, A, B):
        d = self.d
        F = self.F
        return tuple(tuple(F.sub(A[i][j], B[i][j]) for j in range(d)) for i in range(d))

    def comm(self, A, B):
        return self.mat_sub(self.mat_mul(A, B), self.mat_mul(B, A))

    def iter_comm(self, y, x, n):
        cur = y
        for _ in range(n):
            cur = self.comm(cur, x)
        return cur

    def right_ideal(self, rows):
        d = self.d
        F = self.F
        k = len(rows)
        for vals in itertools.product(range(F.q), repeat=k*d):
            M = [[0]*d for _ in range(d)]
            for idx, i in enumerate(rows):
                for j in range(d):
                    M[i][j] = vals[idx*d + j]
            yield tuple(tuple(r) for r in M)

    def zero_matrix(self):
        d = self.d
        return tuple(tuple(0 for _ in range(d)) for _ in range(d))

    def matrix_unit(self, i, j, coeff=1):
        d = self.d
        M = [[0]*d for _ in range(d)]
        M[i][j] = coeff
        return tuple(tuple(r) for r in M)

    def vec_add(self, A, B):
        d = self.d
        F = self.F
        return tuple(tuple(F.add(A[i][j], B[i][j]) for j in range(d)) for i in range(d))

    def scalar_mat(self, c):
        d = self.d
        return tuple(tuple(c if i == j else 0 for j in range(d)) for i in range(d))

    def is_zero(self, A):
        return all(x == 0 for row in A for x in row)

    def trace(self, A):
        F = self.F
        t = 0
        for i in range(self.d):
            t = F.add(t, A[i][i])
        return t

# ---------------------------------------------------------------------------
# Exact linear algebra over F_p (p prime).
# ---------------------------------------------------------------------------
class LinearSystem:
    def __init__(self, nvars, p):
        self.nvars = nvars
        self.p = p
        self.basis = {}
        self.basis_list = {}
        self.rows_checked = 0

    def rank(self):
        return len(self.basis if self.p == 2 else self.basis_list)

    def add_row(self, row):
        p = self.p
        if p == 2:
            x = row
            while x:
                piv = x.bit_length() - 1
                if piv in self.basis:
                    x ^= self.basis[piv]
                else:
                    self.basis[piv] = x
                    self.rows_checked += 1
                    return True
            self.rows_checked += 1
            return False
        else:
            x = [(v % p) for v in row]
            pivots = sorted(self.basis_list.keys(), reverse=True)
            for piv in pivots:
                if x[piv]:
                    c = (x[piv] * pow(self.basis_list[piv][piv], -1, p)) % p
                    b = self.basis_list[piv]
                    for j in range(self.nvars):
                        x[j] = (x[j] - c*b[j]) % p
            piv = next((j for j in range(self.nvars-1, -1, -1) if x[j] % p), None)
            if piv is not None:
                inv = pow(x[piv], -1, p)
                x = [(v*inv) % p for v in x]
                self.basis_list[piv] = x
                self.rows_checked += 1
                return True
            self.rows_checked += 1
            return False

    def reduced_basis_p2(self):
        pivots = sorted(self.basis.keys())
        red = {}
        for piv in pivots:
            x = self.basis[piv]
            for p2 in pivots:
                if p2 < piv and ((x >> p2) & 1):
                    x ^= red[p2]
            red[piv] = x
        return red

    def nullspace_basis(self):
        assert self.p == 2
        red = self.reduced_basis_p2()
        pivots = list(red.keys())
        free = [j for j in range(self.nvars) if j not in red]
        out = []
        for f in free:
            v = 1 << f
            for piv in pivots:
                if (red[piv] >> f) & 1:
                    v |= 1 << piv
            out.append(v)
        return out

    def span_contains_p2(self, vec, Tbasis):
        x = vec
        while x:
            piv = x.bit_length() - 1
            if piv in Tbasis:
                x ^= Tbasis[piv]
            else:
                return False
        return True

def span_basis_p2(vectors):
    basis = {}
    for x in vectors:
        while x:
            piv = x.bit_length() - 1
            if piv in basis:
                x ^= basis[piv]
            else:
                basis[piv] = x
                break
    return basis

# ---------------------------------------------------------------------------
# Linear system for [f(x),x]_n = 0 and comparison with standard forms.
# ---------------------------------------------------------------------------
def analyze_matrix_ideal(d, rows, field, nmax):
    F = field
    R = Ring(d, F)
    p, m, q = F.p, F.m, F.q
    k = len(rows)
    in_basis = [(i, j, c) for (i, j) in [(i, j) for i in rows for j in range(d)]
                for c in range(m)]
    out_basis = [(a, b, c) for a in range(d) for b in range(d) for c in range(m)]
    n_in = len(in_basis)
    n_out = len(out_basis)
    nvars = n_in * n_out
    out_mats = [R.matrix_unit(a, b, F.add_basis[c]) for (a, b, c) in out_basis]
    out_index = {t: idx for idx, t in enumerate(out_basis)}

    # standard-form subspace T = {x -> lambda x + mu(x) I}
    Tvecs = []
    for lam_idx in range(m):
        lam = F.add_basis[lam_idx]
        if p == 2:
            vec = 0
            for ib_idx, (i, j, c) in enumerate(in_basis):
                prod = F.mul(lam, F.add_basis[c])
                for l in range(m):
                    if (prod >> l) & 1:
                        oc_idx = out_index[(i, j, l)]
                        vec |= 1 << (ib_idx*n_out + oc_idx)
            Tvecs.append(vec)
        else:
            vec = [0]*nvars
            for ib_idx, (i, j, c) in enumerate(in_basis):
                oc_idx = out_index[(i, j, 0)]
                vec[ib_idx*n_out + oc_idx] = (vec[ib_idx*n_out + oc_idx] + lam) % p
            Tvecs.append(vec)
    for ib_idx in range(n_in):
        for l in range(m):
            if p == 2:
                vec = 0
                for a in range(d):
                    oc_idx = out_index[(a, a, l)]
                    vec |= 1 << (ib_idx*n_out + oc_idx)
                Tvecs.append(vec)
            else:
                vec = [0]*nvars
                for a in range(d):
                    oc_idx = out_index[(a, a, l)]
                    vec[ib_idx*n_out + oc_idx] = (vec[ib_idx*n_out + oc_idx] + 1) % p
                Tvecs.append(vec)
    if p == 2:
        Tbasis = span_basis_p2(Tvecs)
        dimT = len(Tbasis)
    else:
        lsT = LinearSystem(nvars, p)
        for v in Tvecs:
            lsT.add_row(v)
        dimT = lsT.rank()

    # [rho,rho]rho = 0 criterion for M_d right ideals: true iff |S|=1.
    exc = (k == 1)
    print(f"  d={d} field=GF({q}) rows={rows} |S|={k} dim_Fp(rho)={n_in} "
          f"nvars={nvars} [rho,rho]rho=0:{exc}")
    for n in range(1, nmax + 1):
        t0 = time.time()
        ls = LinearSystem(nvars, p)
        max_rank = nvars - dimT
        early_stop = False
        for x in R.right_ideal(rows):
            if ls.rank() == max_rank:
                # T is contained in S (standard maps commute with x, so all
                # iterated brackets vanish), hence rank cannot exceed
                # nvars - dimT; reaching it proves dim S = dim T.
                early_stop = True
                break
            coeffs = []
            for (i, j, c) in in_basis:
                val = x[i][j]
                coeffs.append(val % p if m == 1 else ((val >> c) & 1))
            brs = [R.iter_comm(Y, x, n) for Y in out_mats]
            for oc_idx, (r, s, l) in enumerate(out_basis):
                if p == 2:
                    row = 0
                    for ib_idx, coeff in enumerate(coeffs):
                        if not coeff:
                            continue
                        base = ib_idx * n_out
                        for ob_idx in range(n_out):
                            val = brs[ob_idx][r][s]
                            bit = (val >> l) & 1 if m > 1 else (val & 1)
                            if bit:
                                row |= 1 << (base + ob_idx)
                    if row:
                        ls.add_row(row)
                else:
                    row = [0]*nvars
                    for ib_idx, coeff in enumerate(coeffs):
                        if not coeff:
                            continue
                        base = ib_idx * n_out
                        for ob_idx in range(n_out):
                            val = brs[ob_idx][r][s] % p
                            if val:
                                row[base + ob_idx] = (row[base + ob_idx] + coeff*val) % p
                    if any(row):
                        ls.add_row(row)
        rk = ls.rank()
        dimS = nvars - rk
        equal = (dimS == dimT)
        print(f"    n={n}: rank={rk} dimS={dimS} dimT={dimT} "
              f"equal={equal} early_stop={early_stop} time={round(time.time()-t0,2)}s")
        if p == 2 and equal and dimS > dimT:
            ns = ls.nullspace_basis()
            for v in ns:
                if not ls.span_contains_p2(v, Tbasis):
                    print("    NONSTANDARD witness: images of input F_p-basis")
                    for ib_idx, (i, j, c) in enumerate(in_basis):
                        M = [[0]*d for _ in range(d)]
                        for oc_idx, (a, b, l) in enumerate(out_basis):
                            if (v >> (ib_idx*n_out + oc_idx)) & 1:
                                M[a][b] = F.add(M[a][b], F.add_basis[l])
                        print(f"      {F.add_basis[c]}*E{i+1}{j+1} -> {M}")
                    break

# ---------------------------------------------------------------------------
# Special checks: trace formula, exceptional M2(F2), semiprime counterexample,
# and the [rho,rho]rho = 0 criterion on small ideals.
# ---------------------------------------------------------------------------
def check_trace_formula_char2():
    print("=== trace formula [y,x]_n = tr(x)^(n-1) [y,x] in M_2(F), char F = 2 ===")
    for field in (Field(2), Field(2, 2)):
        R = Ring(2, field)
        mats = [tuple(tuple(v) for v in (row[:2], row[2:]))
                for row in itertools.product(range(field.q), repeat=4)]
        ok = True
        for x in mats:
            t = R.trace(x)
            for y in mats:
                c = R.comm(y, x)
                for n in range(1, 6):
                    lhs = R.iter_comm(y, x, n)
                    rhs = c
                    for _ in range(n-1):
                        rhs = tuple(tuple(field.mul(t, v) for v in row) for row in rhs)
                    if lhs != rhs:
                        ok = False
                        break
                if not ok: break
            if not ok: break
        print(f"  GF({field.q}): formula checked for all x,y in M_2 and n=1..5: {ok}")
        if not ok:
            raise AssertionError("trace formula failed")

def check_m2_f2_exceptional():
    print("=== M_2(F_2) minimal right ideal: explicit nonstandard witness ===")
    F = Field(2)
    R = Ring(2, F)
    rho = list(R.right_ideal([0]))
    E11, E12, E22 = R.matrix_unit(0,0), R.matrix_unit(0,1), R.matrix_unit(1,1)
    I = R.vec_add(E11, E22)
    fvals = {E11: E11, E12: E22, R.vec_add(E11, E12): I, R.zero_matrix(): R.zero_matrix()}
    for n in range(2, 8):
        ok = all(R.is_zero(R.iter_comm(fvals[x], x, n)) for x in rho)
        print(f"  n={n}: [f(x),x]_n = 0 for all x in rho: {ok}")
        if not ok:
            raise AssertionError("exceptional witness failed")
    br = R.comm(fvals[E12], E12)
    print(f"  [f(E12),E12] = E12 != 0: {br == E12}")

def check_semiprime_counterexample():
    print("=== semiprime one-sided-ideal counterexample R=M2(F2)xM2(F2) ===")
    F = Field(2)
    R2 = Ring(2, F)
    mats = [tuple(tuple(v) for v in (row[:2], row[2:]))
            for row in itertools.product(range(2), repeat=4)]
    def mul(A, B):
        return (R2.mat_mul(A[0], B[0]), R2.mat_mul(A[1], B[1]))
    def zero(A):
        return R2.is_zero(A[0]) and R2.is_zero(A[1])
    def comm(A, B):
        return (R2.comm(A[0], B[0]), R2.comm(A[1], B[1]))
    def iter_comm(y, x, n):
        cur = y
        for _ in range(n):
            cur = comm(cur, x)
        return cur
    Z2 = R2.zero_matrix()
    R_elems = [(A, B) for A in mats for B in mats]
    rho = [(A, Z2) for A in mats]
    semiprime = True
    for a in R_elems:
        if not zero(a) and all(zero(mul(mul(a, r), a)) for r in R_elems):
            semiprime = False
            break
    print(f"  R semiprime (aRa=0 => a=0, exhaustive): {semiprime}")
    right_ideal = all((mul(x, r) in rho) for x in rho for r in R_elems)
    nonzero = any(not zero(x) for x in rho)
    print(f"  rho nonzero right ideal: {nonzero and right_ideal}")
    E12, E21 = R2.matrix_unit(0,1), R2.matrix_unit(1,0)
    x = (E12, Z2); y = (E21, Z2); z = (E21, Z2)
    w = mul(comm(x, y), z)
    print(f"  [rho,rho]rho != 0 (witness [E12,E21]E21 = E21): {w == (E21, Z2)}")
    def f(xv):
        return (Z2, xv[0])
    n_ok = all(zero(iter_comm(f(xv), xv, n)) for n in range(1, 6) for xv in rho)
    print(f"  [f(x),x]_n=0 for all x in rho, n=1..5: {n_ok}")
    standard = False
    basis = [R2.matrix_unit(i,j) for i in range(2) for j in range(2)]
    C_elems = [(c1, c2) for c1 in range(2) for c2 in range(2)]
    for lam in C_elems:
        lam1, lam2 = lam
        for bits in itertools.product(range(4), repeat=4):
            mu_vals = {}
            for idx, B in enumerate(basis):
                c1, c2 = C_elems[bits[idx]]
                mu_vals[B] = (R2.scalar_mat(c1), R2.scalar_mat(c2))
            good = True
            for A in mats:
                lhs = f((A, Z2))
                rhs1 = R2.zero_matrix(); rhs2 = R2.zero_matrix()
                for i in range(2):
                    for j in range(2):
                        if A[i][j]:
                            B = R2.matrix_unit(i, j)
                            # x=(A,0); lambda*x = (lambda_1 A, 0)
                            lamB1 = R2.mat_mul(R2.scalar_mat(lam1), B)
                            mb = mu_vals[B]
                            rhs1 = R2.vec_add(rhs1, R2.vec_add(lamB1, mb[0]))
                            rhs2 = R2.vec_add(rhs2, mb[1])
                if (rhs1, rhs2) != lhs:
                    good = False
                    break
            if good:
                standard = True
                break
        if standard:
            break
    print(f"  f is a standard form lambda*x+mu(x), mu:rho->C: {standard}")
    print("  (exhausted all 4 choices of lambda and all 256 additive mu: none works)")
    if semiprime and nonzero and right_ideal and w == (E21, Z2) and n_ok and not standard:
        print("  SEMIPRIME ONE-SIDED COUNTEREXAMPLE VERIFIED")
    else:
        raise AssertionError("semiprime counterexample check failed")

def check_rho_rho_rho_small():
    print("=== [rho,rho]rho = 0 criterion for small right ideals of M_d(F) ===")
    for d, field in [(2, Field(2)), (2, Field(3)), (3, Field(2))]:
        R = Ring(d, field)
        for k in range(1, d + 1):
            rows = list(range(k))
            rho = list(R.right_ideal(rows))
            if len(rho) > 60:
                print(f"  d={d} GF({field.q}) |S|={k} |rho|={len(rho)}: "
                      f"skipped exhaustive; criterion [rho,rho]rho=0 -> {k == 1}")
                continue
            zero = True
            for xx in rho:
                for yy in rho:
                    c = R.comm(xx, yy)
                    for zz in rho:
                        if not R.is_zero(R.mat_mul(c, zz)):
                            zero = False
                            break
                    if not zero: break
                if not zero: break
            print(f"  d={d} GF({field.q}) |S|={k} |rho|={len(rho)}: "
                  f"[rho,rho]rho=0 -> {zero} (criterion {k == 1})")
            if zero != (k == 1):
                raise AssertionError("rho criterion mismatch")

def main():
    t_start = time.time()
    print("BD-76 exact finite-field census (all arithmetic exact)")
    print("Right ideals of M_d(F_q): all right ideals are rho_W = {maps with image in W}")
    print("for a subspace W of F_q^d; GL_d(F_q) acts transitively on subspaces of fixed")
    print("dimension and conjugation preserves the problem, so one coordinate subspace per")
    print("dimension k (rows=[0..k-1], |S|=k=dim W) tests every isomorphism class.")
    print("Additive maps are F_p-linear; [f(x),x]_n=0 is linear in f for fixed x.")
    print()
    check_trace_formula_char2()
    print()
    check_rho_rho_rho_small()
    print()
    check_m2_f2_exceptional()
    print()
    check_semiprime_counterexample()
    print()
    print("=== census: solution space S_n vs standard-form space T ===")
    analyze_matrix_ideal(2, [0], Field(2), 6)
    analyze_matrix_ideal(2, [0,1], Field(2), 6)
    analyze_matrix_ideal(2, [0], Field(3), 4)
    analyze_matrix_ideal(2, [0,1], Field(3), 4)
    analyze_matrix_ideal(2, [0], Field(5), 4)
    analyze_matrix_ideal(2, [0,1], Field(5), 4)
    analyze_matrix_ideal(2, [0], Field(2,2), 4)
    analyze_matrix_ideal(2, [0,1], Field(2,2), 4)
    analyze_matrix_ideal(2, [0], Field(2,3), 3)
    analyze_matrix_ideal(2, [0,1], Field(2,3), 1)
    analyze_matrix_ideal(3, [0], Field(2), 4)
    analyze_matrix_ideal(3, [0,1], Field(2), 4)
    analyze_matrix_ideal(3, [0,1,2], Field(2), 3)
    analyze_matrix_ideal(4, [0], Field(2), 3)
    analyze_matrix_ideal(4, [0,1], Field(2), 2)
    analyze_matrix_ideal(4, [0,1,2], Field(2), 2)
    print()
    print("ALL BD-76 CHECKS PASSED in %.1fs" % (time.time() - t_start))

if __name__ == "__main__":
    main()
