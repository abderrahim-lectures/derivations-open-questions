#!/usr/bin/env python3
"""Independent exact checker for BD-92 and BD-93 (Benkovic 2015, p. 164).

Standard library only. Builds the 10-dimensional algebra A_10 from the
multiplication table of the report and verifies, over F_3 and F_5:
associativity, unitality, the Peirce decomposition, condition (2), the
centres, the hypotheses (A)-(D) of Theorem 5.1 and (i),(ii) of Theorem 5.3
(as an F_p-algebra and as an R-algebra for R = F_p[x,y]/(x,y)^2), the
failure of (1)-(4), and that delta is a Lie derivation and a Lie triple
derivation outside the standard spaces. All linear algebra is exact
modular Gaussian elimination.
"""

NAMES = ["E0", "E1", "E2", "M0", "M1", "M2", "N", "B0", "B1", "B2"]
IDX = {n: i for i, n in enumerate(NAMES)}
DIM = 10

# Nonzero products of the basis of A_10 (integer coefficients, 2 kept as 2).
PRODUCTS = {
    ("E0", "E0"): (1, "E0"),
    ("E0", "E1"): (1, "E1"), ("E1", "E0"): (1, "E1"),
    ("E0", "E2"): (1, "E2"), ("E2", "E0"): (1, "E2"),
    ("B0", "B0"): (1, "B0"),
    ("B0", "B1"): (1, "B1"), ("B1", "B0"): (1, "B1"),
    ("B0", "B2"): (1, "B2"), ("B2", "B0"): (1, "B2"),
    ("E0", "M0"): (1, "M0"), ("M0", "B0"): (1, "M0"),
    ("E0", "M1"): (1, "M1"), ("M1", "B0"): (1, "M1"),
    ("E0", "M2"): (1, "M2"), ("M2", "B0"): (1, "M2"),
    ("E1", "M0"): (1, "M2"), ("E2", "M1"): (1, "M2"),
    ("M0", "B1"): (1, "M2"), ("M1", "B2"): (1, "M2"),
    ("B0", "N"): (1, "N"), ("N", "E0"): (1, "N"),
    ("M0", "N"): (1, "E2"), ("M1", "N"): (2, "E1"),
    ("N", "M0"): (2, "B2"), ("N", "M1"): (1, "B1"),
}


class Algebra:
    def __init__(self, p, sign=2):
        """sign is the integer coefficient of M1*N and N*M0 (2 or -1)."""
        self.p = p
        self.sign = sign
        self.zero = (0,) * DIM
        self.T = [[[0] * DIM for _ in range(DIM)] for _ in range(DIM)]
        for (a, b), (c, d) in PRODUCTS.items():
            if (a, b) in (("M1", "N"), ("N", "M0")):
                c = sign
            self.T[IDX[a]][IDX[b]][IDX[d]] = c % p

    def e(self, name):
        v = [0] * DIM
        v[IDX[name]] = 1
        return tuple(v)

    def add(self, x, y):
        p = self.p
        return tuple((a + b) % p for a, b in zip(x, y))

    def sub(self, x, y):
        p = self.p
        return tuple((a - b) % p for a, b in zip(x, y))

    def scal(self, c, x):
        p = self.p
        return tuple((c % p) * a % p for a in x)

    def lincomb(self, terms):
        p = self.p
        out = [0] * DIM
        for c, x in terms:
            c %= p
            for k in range(DIM):
                out[k] = (out[k] + c * x[k]) % p
        return tuple(out)

    def mul(self, x, y):
        p = self.p
        out = [0] * DIM
        for i, xi in enumerate(x):
            if xi:
                for j, yj in enumerate(y):
                    if yj:
                        c = xi * yj % p
                        row = self.T[i][j]
                        for k in range(DIM):
                            if row[k]:
                                out[k] = (out[k] + c * row[k]) % p
        return tuple(out)

    def bracket(self, x, y):
        return self.sub(self.mul(x, y), self.mul(y, x))

    def jordan(self, x, y):
        return self.add(self.mul(x, y), self.mul(y, x))

    def apply(self, M, x):
        """M[i][j] = coefficient of e_j in D(e_i)."""
        p = self.p
        out = [0] * DIM
        for j, xj in enumerate(x):
            if xj:
                for i in range(DIM):
                    if M[i][j]:
                        out[i] = (out[i] + M[i][j] * xj) % p
        return tuple(out)

    def trace(self, x):
        return "(" + ", ".join(str(a) for a in x) + ")"


class Echelon:
    """Incremental row-echelon basis over F_p."""

    def __init__(self, ncols, p):
        self.n = ncols
        self.p = p
        self.rows = {}

    def reduce(self, row):
        p = self.p
        row = [x % p for x in row]
        for col in sorted(self.rows):
            c = row[col]
            if c:
                r = self.rows[col]
                row = [(a - c * b) % p for a, b in zip(row, r)]
        return row

    def add(self, row):
        row = self.reduce(row)
        for col, val in enumerate(row):
            if val:
                inv = pow(val, self.p - 2, self.p)
                self.rows[col] = [(x * inv) % self.p for x in row]
                return True
        return False

    def contains(self, row):
        return all(x == 0 for x in self.reduce(row))

    def basis(self):
        return [self.rows[c] for c in sorted(self.rows)]

    def __len__(self):
        return len(self.rows)


def span_basis(vectors, ncols, p):
    e = Echelon(ncols, p)
    for v in vectors:
        e.add(list(v))
    return e.basis()


def nullspace(rows, ncols, p):
    pivots = {}
    for row in rows:
        row = [x % p for x in row]
        for col in sorted(pivots):
            c = row[col]
            if c:
                r = pivots[col]
                row = [(a - c * b) % p for a, b in zip(row, r)]
        for col, val in enumerate(row):
            if val:
                inv = pow(val, p - 2, p)
                pivots[col] = [(x * inv) % p for x in row]
                break
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for col, r in pivots.items():
            v[col] = (-r[f]) % p
        basis.append(v)
    return basis


def same_subspace(B1, B2, p):
    if len(B1) != len(B2):
        return False
    e = Echelon(DIM, p)
    for v in B1:
        e.add(list(v))
    return len(e) == len(B1) and all(e.contains(list(v)) for v in B2)


def check_assoc(alg):
    basis = [alg.e(n) for n in NAMES]
    for x in basis:
        for y in basis:
            xy = alg.mul(x, y)
            for z in basis:
                if alg.mul(xy, z) != alg.mul(x, alg.mul(y, z)):
                    return False
    return True


def check_unit(alg):
    one = alg.add(alg.e("E0"), alg.e("B0"))
    return all(alg.mul(one, x) == x and alg.mul(x, one) == x for x in [alg.e(n) for n in NAMES])


def centre_of_corner(alg, corner_basis):
    p = alg.p
    d = len(corner_basis)
    rows = []
    for cb in corner_basis:
        cols = [alg.bracket(b, cb) for b in corner_basis]
        for k in range(DIM):
            row = [cols[j][k] % p for j in range(d)]
            if any(row):
                rows.append(row)
    return [alg.lincomb(zip(s, corner_basis)) for s in nullspace(rows, d, p)]


def centre_of_A(alg):
    p = alg.p
    basis = [alg.e(n) for n in NAMES]
    rows = []
    for b in basis:
        cols = [alg.bracket(x, b) for x in basis]
        for k in range(DIM):
            row = [cols[j][k] % p for j in range(DIM)]
            if any(row):
                rows.append(row)
    return [tuple(s) for s in nullspace(rows, DIM, p)]


def condition2(alg):
    p = alg.p
    # clause 1: a in eAe, aM = 0 and Na = 0 => a = 0
    eAe = [alg.e(n) for n in ["E0", "E1", "E2"]]
    fAf = [alg.e(n) for n in ["B0", "B1", "B2"]]
    Ms = [alg.e(n) for n in ["M0", "M1", "M2"]]
    Ns = [alg.e("N")]
    rows1 = []
    imgs = []
    for a in eAe:
        imgs.append([alg.mul(a, m) for m in Ms] + [alg.mul(n, a) for n in Ns])
    for pos in range(len(imgs[0])):
        for k in range(DIM):
            row = [imgs[j][pos][k] % p for j in range(len(eAe))]
            if any(row):
                rows1.append(row)
    k1 = len(nullspace(rows1, len(eAe), p))
    imgs = []
    for b in fAf:
        imgs.append([alg.mul(m, b) for m in Ms] + [alg.mul(b, n) for n in Ns])
    rows2 = []
    for pos in range(len(imgs[0])):
        for k in range(DIM):
            row = [imgs[j][pos][k] % p for j in range(len(fAf))]
            if any(row):
                rows2.append(row)
    k2 = len(nullspace(rows2, len(fAf), p))
    return k1, k2


def idempotents_in_span(alg, basis):
    p = alg.p
    d = len(basis)
    out = []
    for num in range(p ** d):
        t = num
        c = []
        for _ in range(d):
            c.append(t % p)
            t //= p
        x = alg.lincomb(zip(c, basis))
        if alg.mul(x, x) == x:
            out.append(x)
    return out


def subalgebra_closure(alg, gens):
    p = alg.p
    ek = Echelon(DIM, p)
    for g in gens:
        ek.add(list(g))
    changed = True
    while changed:
        changed = False
        cur = ek.basis()
        for a in cur:
            for b in cur:
                if ek.add(list(alg.mul(a, b))):
                    changed = True
    return ek.basis()


def R_of_corner(alg, corner_basis):
    gens = []
    for x in corner_basis:
        for y in corner_basis:
            gens.append(alg.bracket(x, y))
    gens.extend(idempotents_in_span(alg, corner_basis))
    return subalgebra_closure(alg, gens)


def prop41(alg, corner_basis, zc_basis):
    """{x in corner : [x, corner] subset Z(corner)} equals Z(corner)."""
    p = alg.p
    d = len(corner_basis)
    zc = Echelon(DIM, p)
    for v in zc_basis:
        zc.add(list(v))
    rows = []
    for cb in corner_basis:
        reds = []
        for bj in corner_basis:
            reds.append(zc.reduce(list(alg.bracket(bj, cb))))
        for k in range(DIM):
            row = [reds[j][k] % p for j in range(d)]
            if any(row):
                rows.append(row)
    sol = [alg.lincomb(zip(s, corner_basis)) for s in nullspace(rows, d, p)]
    return same_subspace(sol, zc_basis, p)


def find_central_ideal(alg, corner_basis, zc_basis):
    p = alg.p
    zc = Echelon(DIM, p)
    for v in zc_basis:
        zc.add(list(v))
    d = len(corner_basis)
    for num in range(1, p ** d):
        t = num
        c = []
        for _ in range(d):
            c.append(t % p)
            t //= p
        g = alg.lincomb(zip(c, corner_basis))
        if g == alg.zero:
            continue
        ideal = [alg.mul(a, g) for a in corner_basis] + [alg.mul(g, a) for a in corner_basis]
        ek_i = Echelon(DIM, p)
        for v in ideal:
            ek_i.add(list(v))
        if len(ek_i) == 0:
            continue
        if all(zc.contains(r) for r in ek_i.basis()):
            return g, ek_i.basis()
    return None


def condition3_for(alg, zE, zF, m0, zA_echelon):
    """Subspace {a+b : a in Z(eAe), b in Z(fAf), a m0 = m0 b} of A."""
    p = alg.p
    dE, dF = len(zE), len(zF)
    rows = []
    for k in range(DIM):
        row = [0] * (dE + dF)
        for i in range(dE):
            row[i] = alg.mul(zE[i], m0)[k] % p
        for j in range(dF):
            row[dE + j] = (-alg.mul(m0, zF[j])[k]) % p
        if any(row):
            rows.append(row)
    sol = nullspace(rows, dE + dF, p)
    images = []
    for s in sol:
        a = alg.lincomb(zip(s[:dE], zE))
        b = alg.lincomb(zip(s[dE:], zF))
        images.append(alg.add(a, b))
    ek_i = Echelon(DIM, p)
    for v in images:
        ek_i.add(list(v))
    inside = all(zA_echelon.contains(r) for r in ek_i.basis())
    equals = inside and len(ek_i) == len(zA_echelon)
    return len(ek_i), equals


def condition4_for(alg, zE, zF, n0, zA_echelon):
    """Subspace {a+b : a in Z(eAe), b in Z(fAf), b n0 = n0 a} of A."""
    p = alg.p
    dE, dF = len(zE), len(zF)
    rows = []
    for k in range(DIM):
        row = [0] * (dE + dF)
        for i in range(dE):
            row[i] = (-alg.mul(n0, zE[i])[k]) % p
        for j in range(dF):
            row[dE + j] = alg.mul(zF[j], n0)[k] % p
        if any(row):
            rows.append(row)
    sol = nullspace(rows, dE + dF, p)
    images = []
    for s in sol:
        a = alg.lincomb(zip(s[:dE], zE))
        b = alg.lincomb(zip(s[dE:], zF))
        images.append(alg.add(a, b))
    ek_i = Echelon(DIM, p)
    for v in images:
        ek_i.add(list(v))
    inside = all(zA_echelon.contains(r) for r in ek_i.basis())
    equals = inside and len(ek_i) == len(zA_echelon)
    return len(ek_i), equals


# ---------- function spaces on End(A) ----------

def build_eq_rows(alg, func, args_iter):
    """Rows of the linear system func(F, *args) = 0 over End(A)."""
    p = alg.p
    n = DIM * DIM
    rows = []
    for args in args_iter:
        blocks = []
        for i in range(DIM):
            for j in range(DIM):
                M = [[0] * DIM for _ in range(DIM)]
                M[i][j] = 1
                out = func(alg, M, *args)
                blocks.append((i * DIM + j, out))
        for k in range(DIM):
            row = [0] * n
            for idx, out in blocks:
                row[idx] = out[k] % p
            if any(row):
                rows.append(row)
    return rows


def r_linearity_rows(alg):
    p = alg.p
    n = DIM * DIM
    basis = [alg.e(nm) for nm in NAMES]
    X = alg.add(alg.e("E1"), alg.e("B1"))
    Y = alg.add(alg.e("E2"), alg.e("B2"))
    rows = []
    for C in (X, Y):
        for u in basis:
            Cu = alg.mul(C, u)
            # M[out][in] = coefficient of e_out in D(e_in)
            L = [[alg.mul(C, basis[i])[k] for i in range(DIM)] for k in range(DIM)]
            for k in range(DIM):
                row = [0] * n
                for j in range(DIM):
                    row[k * DIM + j] = (row[k * DIM + j] + Cu[j]) % p
                for i in range(DIM):
                    if L[k][i]:
                        for j in range(DIM):
                            row[i * DIM + j] = (row[i * DIM + j] - L[k][i] * u[j]) % p
                if any(row):
                    rows.append(row)
    return rows


def f_der(alg, M, x, y):
    dx, dy = alg.apply(M, x), alg.apply(M, y)
    return alg.sub(alg.sub(alg.apply(M, alg.mul(x, y)), alg.mul(dx, y)), alg.mul(x, dy))


def f_jordan(alg, M, x, y):
    dx, dy = alg.apply(M, x), alg.apply(M, y)
    return alg.sub(alg.sub(alg.apply(M, alg.jordan(x, y)), alg.jordan(dx, y)),
                   alg.jordan(x, dy))


def f_lie(alg, M, x, y):
    dx, dy = alg.apply(M, x), alg.apply(M, y)
    return alg.sub(alg.sub(alg.apply(M, alg.bracket(x, y)), alg.bracket(dx, y)),
                   alg.bracket(x, dy))


def f_lt(alg, M, x, y, z):
    dx, dy, dz = alg.apply(M, x), alg.apply(M, y), alg.apply(M, z)
    bxy = alg.bracket(x, y)
    lhs = alg.apply(M, alg.bracket(bxy, z))
    rhs = alg.add(alg.add(alg.bracket(alg.bracket(dx, y), z),
                          alg.bracket(alg.bracket(x, dy), z)),
                  alg.bracket(bxy, dz))
    return alg.sub(lhs, rhs)


def peirce_support_rows(alg):
    """Rows forcing F(eAe+fAf)=0, F(eAf) subset fAe, F(fAe) subset eAe."""
    p = alg.p
    n = DIM * DIM
    rows = []
    for name in ["E0", "E1", "E2", "B0", "B1", "B2"]:
        i = IDX[name]
        for k in range(DIM):
            row = [0] * n
            row[k * DIM + i] = 1
            rows.append(row)
    for name in ["M0", "M1", "M2"]:
        i = IDX[name]
        for k in range(DIM):
            if k != IDX["N"]:
                row = [0] * n
                row[k * DIM + i] = 1
                rows.append(row)
    i = IDX["N"]
    for k in range(DIM):
        if k not in (IDX["M0"], IDX["M1"], IDX["M2"]):
            row = [0] * n
            row[k * DIM + i] = 1
            rows.append(row)
    return rows


def central_vanish_rows(alg, rl_rows, vanish_elems):
    """Rows forcing F(A) subset Z(A) and F(v)=0 for v in vanish_elems."""
    p = alg.p
    n = DIM * DIM
    rows = list(rl_rows)
    zA = centre_of_A(alg)
    zc = Echelon(DIM, p)
    for v in zA:
        zc.add(list(v))
    # a vector w is in Z(A) iff zc.reduce(w) == 0; get rows of that map
    zrows = []
    for k in range(DIM):
        v = [0] * DIM
        v[k] = 1
        red = zc.reduce(v)
        for c in range(DIM):
            if red[c]:
                row = [0] * DIM
                row[c] = red[c] % p
                zrows.append(row)
    for i in range(DIM):
        for r in zrows:
            row = [0] * n
            for k in range(DIM):
                row[k * DIM + i] = r[k] % p
            rows.append(row)
    for v in vanish_elems:
        for k in range(DIM):
            row = [0] * n
            for j in range(DIM):
                row[k * DIM + j] = v[j] % p
            if any(row):
                rows.append(row)
    return rows


def delta_matrix(p):
    M = [[0] * DIM for _ in range(DIM)]
    for name in ["E0", "E1", "E2"]:
        i = IDX[name]
        M[i][i] = 1
        M[IDX["B" + name[1:]]][i] = 1
    M[IDX["N"]][IDX["N"]] = 1
    return [[x % p for x in row] for row in M]


def from_M(M, p):
    return [M[i][j] % p for i in range(DIM) for j in range(DIM)]


def compute_spaces(alg, r_linear):
    p = alg.p
    n = DIM * DIM
    basis = [alg.e(nm) for nm in NAMES]
    pairs = [(x, y) for x in basis for y in basis]
    triples = [(basis[i], basis[j], z) for i in range(DIM) for j in range(i + 1, DIM) for z in basis]
    base_rows = r_linearity_rows(alg) if r_linear else []

    der_rows = list(base_rows) + build_eq_rows(alg, f_der, pairs)
    jor_rows = list(base_rows) + build_eq_rows(alg, f_jordan, pairs)
    lie_rows = list(base_rows) + build_eq_rows(alg, f_lie, pairs)
    lt_rows = list(base_rows) + build_eq_rows(alg, f_lt, triples)
    sj_rows = list(jor_rows) + peirce_support_rows(alg)

    comm = {}
    second = {}
    for x in basis:
        for y in basis:
            b = alg.bracket(x, y)
            if b != alg.zero:
                comm[b] = True
    for v in comm:
        for z in basis:
            b = alg.bracket(v, z)
            if b != alg.zero:
                second[b] = True
    g1_rows = central_vanish_rows(alg, base_rows, comm.keys())
    g2_rows = central_vanish_rows(alg, base_rows, second.keys())

    der_b = nullspace(der_rows, n, p)
    jor_b = nullspace(jor_rows, n, p)
    lie_b = nullspace(lie_rows, n, p)
    lt_b = nullspace(lt_rows, n, p)
    sj_b = nullspace(sj_rows, n, p)
    g1_b = nullspace(g1_rows, n, p)
    g2_b = nullspace(g2_rows, n, p)

    s_lie_b = list(der_b) + list(g1_b)
    s_lt_b = list(der_b) + list(sj_b) + list(g2_b)

    def dim(bases):
        e = Echelon(n, p)
        for b in bases:
            for v in b:
                e.add(list(v))
        return len(e)

    def contains(bases, vec):
        e = Echelon(n, p)
        for b in bases:
            for v in b:
                e.add(list(v))
        return e.contains(list(vec))

    dv = from_M(delta_matrix(p), p)
    return {
        "Der": dim([der_b]), "Jordan": dim([jor_b]), "Sing": dim([sj_b]),
        "LieDer": dim([lie_b]), "LT": dim([lt_b]),
        "Gamma1": dim([g1_b]), "Gamma2": dim([g2_b]),
        "S_Lie": dim([s_lie_b]), "S_LT": dim([s_lt_b]),
        "delta_in_Lie": contains([lie_b], dv),
        "delta_in_LT": contains([lt_b], dv),
        "delta_in_S_Lie": contains([s_lie_b], dv),
        "delta_in_S_LT": contains([s_lt_b], dv),
        "delta_linear_ok": all(sum(r[i] * dv[i] for i in range(n)) % p == 0 for r in base_rows),
    }


def check_delta_direct(alg, zA):
    p = alg.p
    e = alg.e("E0")
    f = alg.e("B0")
    Md = delta_matrix(p)

    def delta(x):
        return alg.apply(Md, x)

    basis = [alg.e(nm) for nm in NAMES]
    lie_ok = True
    for x in basis:
        for y in basis:
            lhs = delta(alg.bracket(x, y))
            rhs = alg.add(alg.bracket(delta(x), y), alg.bracket(x, delta(y)))
            if lhs != rhs:
                lie_ok = False
    lt_ok = True
    for x in basis:
        for y in basis:
            for z in basis:
                lhs = delta(alg.bracket(alg.bracket(x, y), z))
                rhs = alg.add(
                    alg.add(alg.bracket(alg.bracket(delta(x), y), z),
                            alg.bracket(alg.bracket(x, delta(y)), z)),
                    alg.bracket(alg.bracket(x, y), delta(z)))
                if lhs != rhs:
                    lt_ok = False
    zc = Echelon(DIM, p)
    for v in zA:
        zc.add(list(v))
    ZAf = Echelon(DIM, p)
    for z in zA:
        ZAf.add(list(alg.mul(alg.mul(f, z), f)))
    ZAe = Echelon(DIM, p)
    for z in zA:
        ZAe.add(list(alg.mul(alg.mul(e, z), e)))
    a_ok = all(ZAf.contains(list(alg.mul(alg.mul(f, delta(x)), f)))
               for x in [alg.e(nm) for nm in ["E0", "E1", "E2"]])
    b_ok = all(ZAe.contains(list(alg.mul(alg.mul(e, delta(x)), e)))
               for x in [alg.e(nm) for nm in ["B0", "B1", "B2"]])
    cfail = []
    for m in [alg.e(nm) for nm in ["M0", "M1", "M2"]]:
        for n in [alg.e("N")]:
            v = alg.add(alg.mul(alg.mul(e, delta(alg.mul(n, m))), e),
                        alg.mul(alg.mul(f, delta(alg.mul(m, n))), f))
            if not zc.contains(list(v)):
                cfail.append((m, n, v))
    return lie_ok, lt_ok, a_ok, b_ok, cfail


def main():
    for p in (3, 5, 7):
        sign = -1  # the integer table has M1*N = N*M0 = -1; over F_3 that is 2
        print(f"=== A_10 over F_{p} with M1*N = N*M0 = -1 (mod {p}: {(-1) % p}) ===")
        alg = Algebra(p, sign=sign)
        basis = [alg.e(nm) for nm in NAMES]
        print("associative:", check_assoc(alg), "| unital:", check_unit(alg))
        e, f = alg.e("E0"), alg.e("B0")
        print("e^2=e:", alg.mul(e, e) == e, "| f^2=f:", alg.mul(f, f) == f,
              "| ef=fe=0:", alg.mul(e, f) == alg.zero and alg.mul(f, e) == alg.zero,
              "| e,f nonzero:", e != alg.zero and f != alg.zero)
        c_ee = [alg.e(nm) for nm in ["E0", "E1", "E2"]]
        c_ef = [alg.e(nm) for nm in ["M0", "M1", "M2"]]
        c_fe = [alg.e("N")]
        c_ff = [alg.e(nm) for nm in ["B0", "B1", "B2"]]
        print("Peirce dims (eAe,eAf,fAe,fAf):", len(c_ee), len(c_ef), len(c_fe), len(c_ff))
        k1, k2 = condition2(alg)
        print("condition (2) kernels:", k1, k2, "| holds:", k1 == 0 and k2 == 0)

        zA = centre_of_A(alg)
        zE = centre_of_corner(alg, c_ee)
        zF = centre_of_corner(alg, c_ff)
        ZAe = span_basis([alg.mul(z, e) for z in zA], DIM, p)
        ZAf = span_basis([alg.mul(z, f) for z in zA], DIM, p)
        zAe_ok = same_subspace(zE, ZAe, p)
        zAf_ok = same_subspace(zF, ZAf, p)
        print("centre dims Z(A), Z(eAe), Z(fAf):", len(zA), len(zE), len(zF),
              "| Z(eAe)=Z(A)e:", zAe_ok, "| Z(fAf)=Z(A)f:", zAf_ok)
        p41_e = prop41(alg, c_ee, zE)
        p41_f = prop41(alg, c_ff, zF)

        Re = R_of_corner(alg, c_ee)
        Rf = R_of_corner(alg, c_ff)
        A_ok = same_subspace(Re, c_ee, p) and same_subspace(Rf, c_ff, p)
        B_ok = same_subspace(Re, c_ee, p) and zAe_ok
        C_ok = same_subspace(Rf, c_ff, p) and zAf_ok
        D_ok = zAe_ok and zAf_ok and (p41_e or p41_f)
        print("F_p-algebra: dim R(eAe), R(fAf):", len(Re), len(Rf),
              "| (A),(B),(C),(D):", A_ok, B_ok, C_ok, D_ok,
              "| (41) eAe,fAf:", p41_e, p41_f)
        print("F_p-algebra: (i),(ii) of Thm 5.3:", same_subspace(Re, c_ee, p) or zAf_ok,
              same_subspace(Rf, c_ff, p) or zAe_ok)

        X = alg.add(alg.e("E1"), alg.e("B1"))
        Y = alg.add(alg.e("E2"), alg.e("B2"))
        Re_R = span_basis([e, alg.mul(X, e), alg.mul(Y, e)], DIM, p)
        Rf_R = span_basis([f, alg.mul(X, f), alg.mul(Y, f)], DIM, p)
        print("R-algebra R=F_p[x,y]/(x,y)^2: R*e=eAe:", same_subspace(Re_R, c_ee, p),
              "| R*f=fAf:", same_subspace(Rf_R, c_ff, p),
              "| (A)-(D) all hold:", same_subspace(Re_R, c_ee, p) and same_subspace(Rf_R, c_ff, p)
              and zAe_ok and zAf_ok and (p41_e or p41_f),
              "| (i),(ii) hold:", (same_subspace(Re_R, c_ee, p) or zAf_ok)
              and (same_subspace(Rf_R, c_ff, p) or zAe_ok))

        w1 = find_central_ideal(alg, c_ee, zE)
        w2 = find_central_ideal(alg, c_ff, zF)
        print("(1) fails (central ideal in eAe):", w1 is not None,
              "| ideal dim:", 0 if w1 is None else len(w1[1]),
              "| (2) fails (central ideal in fAf):", w2 is not None,
              "| ideal dim:", 0 if w2 is None else len(w2[1]))
        zc_A = Echelon(DIM, p)
        for v in zA:
            zc_A.add(list(v))
        M_all = []
        for num in range(p ** 3):
            t = num
            c = []
            for _ in range(3):
                c.append(t % p)
                t //= p
            M_all.append(alg.lincomb(zip(c, c_ef)))
        N_all = [alg.scal(c, alg.e("N")) for c in range(p)]
        r3 = [condition3_for(alg, zE, zF, m, zc_A) for m in M_all]
        r4 = [condition4_for(alg, zE, zF, n, zc_A) for n in N_all]
        print("(3) dims {a+b : am0=m0b} over all m0:", sorted(set(d for d, _ in r3)),
              "| equals Z(A) for some m0:", any(eq for _, eq in r3))
        print("(4) dims {a+b : bn0=n0a} over all n0:", sorted(set(d for d, _ in r4)),
              "| equals Z(A) for some n0:", any(eq for _, eq in r4))

        lie_ok, lt_ok, a_ok, b_ok, cfail = check_delta_direct(alg, zA)
        print("delta: Lie derivation on all pairs:", lie_ok,
              "| Lie triple on all triples:", lt_ok,
              "| (a):", a_ok, "| (b):", b_ok, "| (c) failures:", len(cfail))
        for m, n, v in cfail:
            mi = NAMES[basis.index(m)]
            ni = NAMES[basis.index(n)]
            print("   (c) fails at m=%s, n=%s, value=%s, central=%s" %
                  (mi, ni, alg.trace(v), zc_A.contains(list(v))))

        sp = compute_spaces(alg, r_linear=False)
        print("F_p-linear dims: Der %d Jordan %d Sing %d LieDer %d LT %d Gamma1 %d Gamma2 %d S_Lie %d S_LT %d" %
              (sp["Der"], sp["Jordan"], sp["Sing"], sp["LieDer"], sp["LT"],
               sp["Gamma1"], sp["Gamma2"], sp["S_Lie"], sp["S_LT"]))
        print("delta in LieDer:", sp["delta_in_Lie"], "| in LT:", sp["delta_in_LT"],
              "| in Der+Gamma1:", sp["delta_in_S_Lie"], "| in Der+Sing+Gamma2:", sp["delta_in_S_LT"])

        rl = compute_spaces(alg, r_linear=True)
        print("R-linear dims: Der %d Jordan %d Sing %d LieDer %d LT %d Gamma1 %d Gamma2 %d S_Lie %d S_LT %d" %
              (rl["Der"], rl["Jordan"], rl["Sing"], rl["LieDer"], rl["LT"],
               rl["Gamma1"], rl["Gamma2"], rl["S_Lie"], rl["S_LT"]))
        print("delta R-linear:", rl["delta_linear_ok"],
              "| in R-linear LieDer:", rl["delta_in_Lie"], "| in R-linear LT:", rl["delta_in_LT"],
              "| in R-linear Der+Gamma1:", rl["delta_in_S_Lie"],
              "| in R-linear Der+Sing+Gamma2:", rl["delta_in_S_LT"])
        print()

    print("ALL INDEPENDENT BD-92/BD-93 CHECKS DONE")


if __name__ == "__main__":
    main()
