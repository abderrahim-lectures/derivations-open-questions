#!/usr/bin/env python3
"""
BD-75 exact checker: Semrl's question on 2-local derivations of
infinite-dimensional Lie algebras.

All arithmetic is exact: Fraction for Q, integers mod p for finite fields.
No floating point, no randomized tests.

Model of the thin Lie algebra L over a field F (char 0 or F_p):
  L = F e_1 (+) V,  V = F[t]  (e_n <-> t^(n-2) for n >= 2, so e_2 <-> 1),
  [e_1, v] = t v,  V abelian.
An element is a pair (c, v) meaning c e_1 + v(t).
The bracket is [(c,v),(d,w)] = (0, c*t*w - d*t*v).

Derivations of L (proved in the report, checked here):
  D_{a,u,beta}(c,v) = (a*c, a*t*v'(t) + beta(t)*v(t) + c*u(t)),
  a in F, u in V, beta in V.
"""
from fractions import Fraction as Fr

# ---------- exact field arithmetic ----------
class Field:
    def __init__(self, p=0):
        self.p = p  # 0 means Q
        self.zero = Fr(0) if p == 0 else 0
        self.one = Fr(1) if p == 0 else 1
    def add(self, a, b):
        if self.p == 0: return a + b
        return (a + b) % self.p
    def sub(self, a, b):
        if self.p == 0: return a - b
        return (a - b) % self.p
    def mul(self, a, b):
        if self.p == 0: return a * b
        return (a * b) % self.p
    def neg(self, a):
        if self.p == 0: return -a
        return (-a) % self.p
    def inv(self, a):
        if self.p == 0:
            if a == 0: raise ZeroDivisionError("zero")
            return Fr(1) / a
        if a % self.p == 0: raise ZeroDivisionError("zero")
        return pow(a % self.p, self.p - 2, self.p)
    def iszero(self, a):
        if self.p == 0: return a == 0
        return a % self.p == 0
    def eq(self, a, b):
        return self.iszero(self.sub(a, b))
    def from_int(self, n):
        return Fr(n) if self.p == 0 else n % self.p

# ---------- polynomials over a Field ----------
class Poly:
    def __init__(self, F, coeffs=None):
        self.F = F
        if coeffs is None: coeffs = []
        c = list(coeffs)
        while c and F.iszero(c[-1]):
            c.pop()
        self.c = c
    @staticmethod
    def zero(F): return Poly(F, [])
    @staticmethod
    def const(F, a): return Poly(F, [a])
    @staticmethod
    def t(F): return Poly(F, [F.zero, F.one])
    def iszero(self): return len(self.c) == 0
    def deg(self): return len(self.c) - 1
    def coeff(self, k):
        if k < 0 or k >= len(self.c):
            return self.F.zero
        return self.c[k]
    def __add__(self, other):
        F = self.F; n = max(len(self.c), len(other.c))
        return Poly(F, [F.add(self.coeff(k), other.coeff(k)) for k in range(n)])
    def __sub__(self, other):
        F = self.F; n = max(len(self.c), len(other.c))
        return Poly(F, [F.sub(self.coeff(k), other.coeff(k)) for k in range(n)])
    def __neg__(self):
        F = self.F
        return Poly(F, [F.neg(x) for x in self.c])
    def __mul__(self, other):
        F = self.F
        if self.iszero() or other.iszero(): return Poly.zero(F)
        out = [F.zero] * (len(self.c) + len(other.c) - 1)
        for i, a in enumerate(self.c):
            if F.iszero(a): continue
            for j, b in enumerate(other.c):
                out[i + j] = F.add(out[i + j], F.mul(a, b))
        return Poly(F, out)
    def scale(self, a):
        F = self.F
        return Poly(F, [F.mul(a, x) for x in self.c])
    def deriv(self):
        F = self.F
        return Poly(F, [F.mul(F.from_int(k), self.c[k]) for k in range(1, len(self.c))])
    def mul_t(self):
        F = self.F
        return Poly(F, [F.zero] + self.c)
    def divmod(self, other):
        F = self.F
        if other.iszero(): raise ZeroDivisionError("poly division by zero")
        a = list(self.c); b = other.c
        db = len(b) - 1; lead = b[-1]
        if len(a) - 1 < db:
            return Poly.zero(F), self
        q = [F.zero] * (len(a) - db)
        for k in range(len(a) - 1 - db, -1, -1):
            if k >= len(a): continue
            coef = a[k + db]
            if F.iszero(coef): continue
            factor = F.mul(coef, F.inv(lead))
            q[k] = factor
            for j in range(db + 1):
                a[k + j] = F.sub(a[k + j], F.mul(factor, b[j]))
        return Poly(F, q), Poly(F, a[:db] if db > 0 else [])
    def __eq__(self, other):
        F = self.F
        n = max(len(self.c), len(other.c))
        return all(F.eq(self.coeff(k), other.coeff(k)) for k in range(n))
    def __repr__(self):
        if not self.c: return "0"
        return "+".join(f"{x}*t^{k}" for k, x in enumerate(self.c) if not self.F.iszero(x))

# ---------- elements and brackets ----------
class ThinLie:
    def __init__(self, F):
        self.F = F
    def elt(self, c, v):
        return (c, v)
    def e1(self): return (self.F.one, Poly.zero(self.F))
    def en(self, n):
        assert n >= 1
        if n == 1: return self.e1()
        return (self.F.zero, Poly(self.F, [self.F.zero] * (n - 2) + [self.F.one]))
    def bracket(self, x, y):
        F = self.F; (c, v), (d, w) = x, y
        # [c e1 + v, d e1 + w] = c [e1,w] - d [e1,v] = c t w - d t v
        return (F.zero, (w.mul_t().scale(c)) - (v.mul_t().scale(d)))
    def add(self, x, y):
        F = self.F; return (F.add(x[0], y[0]), x[1] + y[1])
    def sub(self, x, y):
        F = self.F; return (F.sub(x[0], y[0]), x[1] - y[1])
    def scale(self, a, x):
        F = self.F; return (F.mul(a, x[0]), x[1].scale(a))
    def eq(self, x, y):
        F = self.F; return F.eq(x[0], y[0]) and (x[1] == y[1])

def deriv_apply(L, params, x):
    """D_{a,u,beta}(c,v) = (a*c, a*t*v' + beta*v + c*u)."""
    F = L.F; a, u, beta = params
    c, v = x
    first = F.mul(a, c)
    second = (v.deriv().mul_t().scale(a)) + (beta * v) + (u.scale(c))
    return (first, second)

def is_derivation_on_basis(L, params, N):
    """Check D([e_i,e_j]) = [D e_i,e_j] + [e_i,D e_j] for 1<=i,j<=N."""
    for i in range(1, N + 1):
        ei = L.en(i)
        for j in range(1, N + 1):
            ej = L.en(j)
            lhs = deriv_apply(L, params, L.bracket(ei, ej))
            rhs = L.add(L.bracket(deriv_apply(L, params, ei), ej),
                        L.bracket(ei, deriv_apply(L, params, ej)))
            if not L.eq(lhs, rhs):
                return False, (i, j)
    return True, None

def delta_AY(L, x):
    """Ayupov-Yusupov Delta: (c,v) -> (0,v) if c != 0 else (0,0)."""
    F = L.F; c, v = x
    if F.iszero(c): return (F.zero, Poly.zero(F))
    return (F.zero, v)

def is_2local_delta_AY(L, x, y):
    """Explicit derivation choice matching Delta at x and y. Returns params or None."""
    F = L.F
    cx, vx = x; cy, vy = y
    zx = F.iszero(cx); zy = F.iszero(cy)
    if zx and zy:
        params = (F.zero, Poly.zero(F), Poly.zero(F))          # D = 0
    elif zx and not zy:
        # D(e1) = u = vy / cy, D|_V = 0  (a=0, beta=0, u=vy/cy)
        params = (F.zero, vy.scale(F.inv(cy)), Poly.zero(F))
    elif (not zx) and zy:
        params = (F.zero, vx.scale(F.inv(cx)), Poly.zero(F))
    else:
        # D(e1) = 0, D|_V = id: a=0, u=0, beta=1
        params = (F.zero, Poly.zero(F), Poly.const(F, F.one))
    return params

def delta_AY_is_2local_at(L, x, y):
    params = is_2local_delta_AY(L, x, y)
    return (L.eq(deriv_apply(L, params, x), delta_AY(L, x)) and
            L.eq(deriv_apply(L, params, y), delta_AY(L, y)))

# ---------- checks ----------
def check_lie_axioms(F, N):
    L = ThinLie(F)
    # alternating on basis
    for i in range(1, N + 1):
        if not L.eq(L.bracket(L.en(i), L.en(i)), (F.zero, Poly.zero(F))):
            return False, ("alt", i)
    # Jacobi on all basis triples (trilinear => all elements)
    for i in range(1, N + 1):
        for j in range(1, N + 1):
            for k in range(1, N + 1):
                ei, ej, ek = L.en(i), L.en(j), L.en(k)
                t1 = L.bracket(ei, L.bracket(ej, ek))
                t2 = L.bracket(ej, L.bracket(ek, ei))
                t3 = L.bracket(ek, L.bracket(ei, ej))
                s = L.add(L.add(t1, t2), t3)
                if not s[1].iszero() or not F.iszero(s[0]):
                    return False, ("jacobi", i, j, k)
    return True, None

def check_deriv_formula_linear_parameters(F, N, K):
    """Because D_{a,u,beta} is linear in (a,u,beta), verify the derivation
    identity for the parameter basis: a=1,u=0,beta=0; a=0,u=e_k; a=0,beta=e_k,
    for k=2..K. This proves the identity identically in all parameters."""
    L = ThinLie(F)
    zero = Poly.zero(F)
    params_list = [(F.one, zero, zero)]
    for k in range(2, K + 1):
        u = Poly(F, [F.zero] * (k - 2) + [F.one])
        params_list.append((F.zero, u, zero))
        params_list.append((F.zero, zero, u))
    for idx, params in enumerate(params_list):
        ok, bad = is_derivation_on_basis(L, params, N)
        if not ok:
            return False, (idx, bad)
    return True, None

def check_AY_2local_finite(F, D):
    """Exhaustively check the 2-local property of Delta_AY on all elements with
    c in F and v of degree <= D (i.e. supported on e_1..e_{D+2})."""
    L = ThinLie(F)
    if F.p == 0:
        raise ValueError("use finite field for exhaustive enumeration")
    polys = [Poly(F, list(digits)) for digits in _all_digits(F.p, D + 1)]
    elements = [(c, v) for c in range(F.p) for v in polys]
    count = 0
    for x in elements:
        for y in elements:
            if not delta_AY_is_2local_at(L, x, y):
                return False, (count, x, y)
            count += 1
    return True, count

def _all_digits(p, n):
    if n == 0:
        yield ()
        return
    for rest in _all_digits(p, n - 1):
        for d in range(p):
            yield rest + (d,)

def check_AY_not_derivation(F):
    L = ThinLie(F)
    zero = Fr(0) if F.p == 0 else 0
    one = Fr(1) if F.p == 0 else 1
    t = Poly.t(F)
    if F.p != 2:
        x = (one, Poly.const(F, one))
        y = (F.neg(one), Poly.const(F, one))
    else:
        x = (one, Poly.const(F, one))
        y = (one, t)
    s = L.add(x, y)
    lhs = delta_AY(L, s)
    rhs = L.add(delta_AY(L, x), delta_AY(L, y))
    return (not L.eq(lhs, rhs)), (x, y, lhs, rhs)

def check_AY_homogeneous(F):
    """Delta(lam x) = lam Delta(x) on all pairs lam, x (small truncation)."""
    L = ThinLie(F)
    if F.p == 0: raise ValueError("finite fields only")
    D = 3
    for lam in range(F.p):
        for digits in _all_digits(F.p, D + 1):
            v = Poly(F, list(digits))
            for c in range(F.p):
                x = (c, v)
                lhs = delta_AY(L, L.scale(lam, x))
                rhs = L.scale(lam, delta_AY(L, x))
                if not L.eq(lhs, rhs):
                    return False, (lam, x)
    return True, None

# ---------- classification of 2-local derivations on L (char 0) ----------
def phi_poly_eval(F, v, terms):
    """terms: list of (R_k, k), R_k Poly, evaluates sum R_k(t)*v^k."""
    out = Poly.zero(F)
    for R, k in terms:
        vk = Poly.const(F, F.one)
        for _ in range(k):
            vk = vk * v
        out = out + (R * vk)
    return out

def delta_phi(L, terms, x):
    """Delta_phi(c e1 + v) = c * phi(v/c) if c!=0, else 0."""
    F = L.F; c, v = x
    if F.iszero(c): return (F.zero, Poly.zero(F))
    vc = v.scale(F.inv(c))
    val = phi_poly_eval(F, vc, terms)
    return (F.zero, val.scale(c))

def check_delta_phi_2local_finite(F, terms, D):
    """Exhaustive 2-local check for Delta_phi on finite truncation, using the
    constructive derivation choice (a=0): u,beta from
      u + beta*V = phi(V),  u + beta*W = phi(W),  V=v/c, W=w/d."""
    L = ThinLie(F)
    polys = [Poly(F, list(digits)) for digits in _all_digits(F.p, D + 1)]
    elements = [(c, v) for c in range(F.p) for v in polys]
    zero = Poly.zero(F)
    count = 0
    for x in elements:
        cx, vx = x
        for y in elements:
            cy, vy = y
            zx = (cx % F.p == 0); zy = (cy % F.p == 0)
            if zx and zy:
                params = (F.zero, zero, zero)
            elif zx:
                # x in V, y has cy!=0: Delta(x)=0, Delta(y)=cy*phi(W), W=vy/cy
                W = vy.scale(F.inv(cy))
                u = phi_poly_eval(F, W, terms)
                params = (F.zero, u, zero)  # D(y)=cy*u=Delta(y), D(x)=0
            elif zy:
                V = vx.scale(F.inv(cx))
                u = phi_poly_eval(F, V, terms)
                params = (F.zero, u, zero)
            else:
                V = vx.scale(F.inv(cx)); W = vy.scale(F.inv(cy))
                diffVW = V - W
                if diffVW.iszero():
                    beta = zero
                else:
                    num = phi_poly_eval(F, V, terms) - phi_poly_eval(F, W, terms)
                    quot, rem = num.divmod(diffVW)
                    if not rem.iszero():
                        return False, ("not divisible", count, x, y, V, W, num, diffVW, rem)
                    beta = quot
                u = phi_poly_eval(F, V, terms) - (beta * V)
                params = (F.zero, u, beta)
            if not (L.eq(deriv_apply(L, params, x), delta_phi(L, terms, x)) and
                    L.eq(deriv_apply(L, params, y), delta_phi(L, terms, y))):
                return False, (count, x, y, params)
            count += 1
    return True, count

def check_congruence_terms(F, terms, D):
    """Exact check of (a-b) | (phi(a)-phi(b)) on all polynomials of degree<=D."""
    for ad in _all_digits(F.p, D + 1):
        a = Poly(F, list(ad))
        for bd in _all_digits(F.p, D + 1):
            b = Poly(F, list(bd))
            if a == b: continue
            num = phi_poly_eval(F, a, terms) - phi_poly_eval(F, b, terms)
            den = a - b
            q, r = num.divmod(den)
            if not r.iszero():
                return False, (a, b, r)
    return True, None

def linear_solve(F, rows, nvars):
    """Exact Gaussian elimination. rows: list of (coeffs list length nvars, rhs).
    Returns (consistent, particular solution or None, rank)."""
    A = [list(map(lambda x: x, coeffs)) + [rhs] for coeffs, rhs in rows]
    m = len(A); n = nvars; pivots = []; r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if not F.iszero(A[i][c]):
                piv = i; break
        if piv is None: continue
        A[r], A[piv] = A[piv], A[r]
        inv = F.inv(A[r][c])
        A[r] = [F.mul(inv, x) for x in A[r]]
        for i in range(m):
            if i != r and not F.iszero(A[i][c]):
                factor = A[i][c]
                A[i] = [F.sub(A[i][j], F.mul(factor, A[r][j])) for j in range(n + 1)]
        pivots.append(c); r += 1
        if r == m: break
    for i in range(r, m):
        if all(F.iszero(A[i][j]) for j in range(n)) and not F.iszero(A[i][n]):
            return False, None, r
    sol = [F.zero] * n
    for i, c in enumerate(pivots):
        sol[c] = A[i][n]
    return True, sol, r

def check_tang_example44_fails(F):
    """Tang Example 4.4 (Omega with theta=(1,1), lambda=2, q=3): not 2-local.
    Exhibits x = e_3 (t) and y = e_3+e_4 (t+t^2) with Delta(x)=2e_3=2t,
    Delta(y)=0 and proves no derivation D_{a,u,beta} matches both."""
    # Unknowns: a, then beta coefficients b_0..b_K (u does not enter V inputs).
    # D(c,v) on V is a*t*v' + beta*v, where beta = sum b_k t^k.
    L = ThinLie(F); K = 6; t = Poly.t(F)
    x = (F.zero, t); y = (F.zero, t + t * t)
    target_x = (F.zero, t.scale(F.from_int(2)))
    target_y = (F.zero, Poly.zero(F))
    # equations: coefficients of D(x)-target_x and D(y)-target_y, degrees 0..K+3
    rows = []
    # unknowns: index 0 = a; index 1+k = b_k (k=0..K)
    def lin_row(v, target, alpha_coef_deriv_terms):
        # D(v) - target = a*(t v') + sum_k b_k*(t^k v) - target
        eqs = []
        tvp = v.deriv().mul_t()
        targ = target.c
        for deg in range(0, K + 6):
            coeffs = []
            coeffs.append(tvp.coeff(deg))
            for k in range(K + 1):
                # coeff of t^deg in t^k * v = v.coeff(deg-k)
                coeffs.append(v.coeff(deg - k))
            rhs = targ[deg] if deg < len(targ) else F.zero
            eqs.append((coeffs, rhs))
        return eqs
    rows += lin_row(x[1], target_x[1], None)
    rows += lin_row(y[1], target_y[1], None)
    consistent, sol, rank = linear_solve(F, rows, 1 + K + 1)
    return (not consistent), rank, sol

def check_phi_v2_not_tang(F, K=6):
    """Show Delta_{phi}, phi(v)=v^2, char 0, is not of the form D + Omega_Tang
    (with Omega(c e1+v) = theta(t) v for c != 0, theta independent of x).
    Delta(e_1)=0 and Omega(e_1)=0 force D(e_1)=a e_1+u=0, so a=0,u=0.
    Then for every v: v^2 = Delta(e_1+v) = D(e_1+v)+Omega(e_1+v)
    = beta(t) v + theta(t) v = gamma(t) v.  Taking v=1 gives gamma=1 and
    v=t gives gamma*t = t^2, i.e. t = t^2, contradiction."""
    rows = []
    # unknowns gamma_0..gamma_K; gamma = 1
    for d in range(K + 1):
        row = [F.one if j == d else F.zero for j in range(K + 1)]
        rhs = F.one if d == 0 else F.zero
        rows.append((row, rhs))
    # gamma*t = t^2
    for d in range(1, K + 2):
        row = [F.one if j == d - 1 else F.zero for j in range(K + 1)]
        rhs = F.one if d == 2 else F.zero
        rows.append((row, rhs))
    consistent, sol, rank = linear_solve(F, rows, K + 1)
    return (not consistent), rank

def main():
    out = []
    def log(s):
        out.append(s); print(s, flush=True)

    log("BD-75 exact checker: thin Lie algebra and 2-local derivations")
    log("=" * 66)

    # 1. Lie algebra axioms
    for p in (0, 2, 3, 5, 7):
        F = Field(p); name = "Q" if p == 0 else f"F_{p}"
        ok, bad = check_lie_axioms(F, 9 if p == 0 else 6)
        log(f"[1] Lie axioms (alternating + Jacobi on basis triples) over {name}: "
            f"{'PASS' if ok else 'FAIL ' + str(bad)}")
        assert ok

    # 2. Derivation formula identically in parameters
    for p in (0, 2, 3, 5, 7):
        F = Field(p); name = "Q" if p == 0 else f"F_{p}"
        N = 9 if p == 0 else 6
        K = 7 if p == 0 else 5
        ok, bad = check_deriv_formula_linear_parameters(F, N, K)
        log(f"[2] D_(a,u,beta) derivation identity on basis brackets, parameter basis "
            f"(N={N},K={K}) over {name}: {'PASS' if ok else 'FAIL ' + str(bad)}")
        assert ok

    # 3. Delta_AY: homogeneous, 2-local exhaustive on finite truncations,
    #    non-derivation over every tested field
    for p, D in ((2, 3), (3, 2), (5, 1), (7, 0)):
        F = Field(p)
        okh, badh = check_AY_homogeneous(F)
        ok2, res2 = check_AY_2local_finite(F, D)
        oknd, wit = check_AY_not_derivation(F)
        log(f"[3] Delta_AY over F_{p}: homogeneous {okh}; 2-local on all pairs of "
            f"degree<={D} truncation ({res2 if ok2 else 'FAIL'}) {ok2}; "
            f"non-derivation witness {oknd}")
        if not okh:
            log("    homogeneous failure: " + str(badh))
        if not ok2:
            log("    2-local failure: " + str(res2))
        assert okh and ok2 and oknd
    for p in (0, 2, 3, 5, 7):
        F = Field(p)
        oknd, wit = check_AY_not_derivation(F)
        name = "Q" if p == 0 else f"F_{p}"
        log(f"[3] Delta_AY non-additivity witness over {name}: {'PASS' if oknd else 'FAIL'}")
        assert oknd

    # 4. Classification of 2-local derivations on L over F_p: examples phi
    log("[4] 2-local derivations Delta_phi, char p checks "
        "(phi(v)=sum_k R_k(t) v^k, (a-b)|(phi(a)-phi(b)))")
    for p, D in ((2, 2), (3, 1), (5, 1)):
        F = Field(p)
        test_terms = [
            ("v", [(Poly.const(F, F.one), 1)]),
            ("t*v", [(Poly.t(F), 1)]),
            ("v^2", [(Poly.const(F, F.one), 2)]),
            ("t*v + v^2", [(Poly.t(F), 1), (Poly.const(F, F.one), 2)]),
        ]
        for name_phi, terms in test_terms:
            okc, badc = check_congruence_terms(F, terms, D)
            ok2, res2 = check_delta_phi_2local_finite(F, terms, D)
            log(f"    F_{p}, phi={name_phi}: congruence {okc}, "
                f"2-local on degree<={D} truncation {ok2} ({res2 if ok2 else badc})")
            assert okc and ok2

    # 5. Char 0 checks over Q on structured families (exact Fractions)
    log("[5] Q checks of Delta_phi structured families (exact Fractions)")
    FQ = Field(0)
    LQ = ThinLie(FQ)
    terms_v2 = [(Poly.const(FQ, FQ.one), 2)]
    terms_v = [(Poly.const(FQ, FQ.one), 1)]
    terms_tv = [(Poly.t(FQ), 1)]
    samples = []
    for c in [Fr(0), Fr(1), Fr(-1), Fr(2), Fr(1, 2)]:
        for vc in [{}, {0: Fr(1)}, {1: Fr(1)}, {0: Fr(1), 1: Fr(1)},
                   {0: Fr(1), 1: Fr(-2)}, {2: Fr(1), 4: Fr(3)}]:
            coeffs = [vc.get(k, Fr(0)) for k in range(5)]
            samples.append((c, Poly(FQ, coeffs)))
    for name_phi, terms in (("v", terms_v), ("t*v", terms_tv), ("v^2", terms_v2)):
        ok = True; bad = None
        for x in samples:
            for y in samples:
                cx, vx = x; cy, vy = y
                zx = (cx == 0); zy = (cy == 0)
                zero = Poly.zero(FQ)
                if zx and zy:
                    params = (FQ.zero, zero, zero)
                elif zx:
                    W = vy.scale(FQ.inv(cy)); u = phi_poly_eval(FQ, W, terms)
                    params = (FQ.zero, u, zero)
                elif zy:
                    V = vx.scale(FQ.inv(cx)); u = phi_poly_eval(FQ, V, terms)
                    params = (FQ.zero, u, zero)
                else:
                    V = vx.scale(FQ.inv(cx)); W = vy.scale(FQ.inv(cy))
                    if V == W: beta = zero
                    else:
                        num = phi_poly_eval(FQ, V, terms) - phi_poly_eval(FQ, W, terms)
                        beta, rem = num.divmod(V - W)
                        if not rem.iszero(): ok = False; bad = (x, y, "rem"); break
                    u = phi_poly_eval(FQ, V, terms) - (beta * V)
                    params = (FQ.zero, u, beta)
                if not (LQ.eq(deriv_apply(LQ, params, x), delta_phi(LQ, terms, x)) and
                        LQ.eq(deriv_apply(LQ, params, y), delta_phi(LQ, terms, y))):
                    ok = False; bad = (x, y, params); break
            if not ok: break
        log(f"    Q, phi={name_phi}: 2-local construction on {len(samples)}^2 sample pairs: "
            f"{'PASS' if ok else 'FAIL ' + str(bad)}")
        assert ok
    # non-additivity of Delta_{v^2}: x=e1+e2, y=e1.  Delta(x)=e2, Delta(y)=0,
    # x+y=2e1+e2, Delta(x+y)=(1/2)e2 != e2.
    x = (FQ.one, Poly.const(FQ, FQ.one))
    y = (FQ.one, Poly.zero(FQ))
    lhs = delta_phi(LQ, terms_v2, LQ.add(x, y))
    rhs = LQ.add(delta_phi(LQ, terms_v2, x), delta_phi(LQ, terms_v2, y))
    exp_lhs = (FQ.zero, Poly.const(FQ, Fr(1, 2)))
    exp_rhs = (FQ.zero, Poly.const(FQ, FQ.one))
    ok_nonadd = LQ.eq(lhs, exp_lhs) and LQ.eq(rhs, exp_rhs) and not LQ.eq(lhs, rhs)
    log(f"    Q, phi=v^2: Delta(e1+e2)+Delta(e1) = e2 != (1/2)e2 = Delta(2e1+e2): "
        f"{'PASS' if ok_nonadd else 'FAIL'}")
    assert ok_nonadd

    # 6. Tang Example 4.4 exact failure over Q and F_p
    log("[6] Tang arXiv:2003.05627 Example 4.4 (theta=(1,1), lambda=2, q=3): exact failure")
    for p in (0, 3, 5, 7):
        F = Field(p); name = "Q" if p == 0 else f"F_{p}"
        okfail, rank, sol = check_tang_example44_fails(F)
        log(f"    over {name}: no derivation matches e_3 -> 2e_3, e_3+e_4 -> 0: "
            f"{'PASS (inconsistent, rank ' + str(rank) + ')' if okfail else 'FAIL'}")
        assert okfail

    # 7. phi=v^2 is outside Tang's class (linear-in-v Omega plus derivation)
    ok_out, rank2 = check_phi_v2_not_tang(FQ)
    log(f"[7] Delta_(v^2) is not derivation + Tang Omega (linear in v): {'PASS' if ok_out else 'FAIL'}")
    assert ok_out

    # 8. General split-extension family F e (+) V, [e,v]=N v, V abelian nonzero:
    #    Delta(c e + v) = (0,v) if c!=0 else 0 is 2-local non-derivation.
    log("[8] General split extension F e (+) V (V abelian, N arbitrary linear): "
        "Delta(c,v)=(0,v) if c!=0 else 0")
    import itertools
    def test_split(F, d, Nmats):
        p = F.p
        elems = [(c, v) for c in range(p) for v in itertools.product(range(p), repeat=d)]
        basis = [(1, tuple([0] * d))] +                 [(0, tuple([1 if j == i else 0 for j in range(d)])) for i in range(d)]
        for Nmat in Nmats:
            def act_N(v):
                return tuple(sum(Nmat[i][j] * v[j] for j in range(d)) % p for i in range(d))
            def br(x, y):
                c, v = x; dd, w = y
                Nw = act_N(w); Nv = act_N(v)
                return (0, tuple((c * Nw[i] - dd * Nv[i]) % p for i in range(d)))
            def Dapply(params, x):
                kind = params[0]; c, v = x
                if kind == 0:
                    return (0, tuple([0] * d))
                if kind == 1:
                    u = params[1]
                    return (0, tuple((c * u[i]) % p for i in range(d)))
                return (0, tuple(v))
            # check derivations: kind 1 for every u basis vector, kind 2
            for i in range(d):
                u = tuple([1 if j == i else 0 for j in range(d)])
                params = (1, u)
                for xx in basis:
                    for yy in basis:
                        lhs = Dapply(params, br(xx, yy))
                        r1 = br(Dapply(params, xx), yy); r2 = br(xx, Dapply(params, yy))
                        rhs = (0, tuple((r1[1][k] + r2[1][k]) % p for k in range(d)))
                        assert lhs == rhs, (p, d, Nmat, i, xx, yy)
            params = (2,)
            for xx in basis:
                for yy in basis:
                    lhs = Dapply(params, br(xx, yy))
                    r1 = br(Dapply(params, xx), yy); r2 = br(xx, Dapply(params, yy))
                    rhs = (0, tuple((r1[1][k] + r2[1][k]) % p for k in range(d)))
                    assert lhs == rhs, (p, d, Nmat, 2, xx, yy)
            def delta(x):
                c, v = x
                return (0, tuple([0] * d)) if c % p == 0 else (0, tuple(v))
            for x in elems:
                cx, vx = x
                for y in elems:
                    cy, vy = y
                    if cx % p == 0 and cy % p == 0:
                        params = (0,)
                    elif cx % p == 0:
                        inv = pow(cy % p, p - 2, p)
                        params = (1, tuple((vy[k] * inv) % p for k in range(d)))
                    elif cy % p == 0:
                        inv = pow(cx % p, p - 2, p)
                        params = (1, tuple((vx[k] * inv) % p for k in range(d)))
                    else:
                        params = (2,)
                    assert Dapply(params, x) == delta(x), (p, d, Nmat, x, y)
                    assert Dapply(params, y) == delta(y), (p, d, Nmat, x, y)
            # non-additivity witness
            v0 = tuple([1] + [0] * (d - 1))
            if p != 2:
                x = (1, v0); y = (p - 1, v0)
            else:
                x = (1, v0); y = (1, tuple([0] * d))
            sx = ((x[0] + y[0]) % p, tuple((x[1][k] + y[1][k]) % p for k in range(d)))
            assert delta(sx) != (0, tuple((delta(x)[1][k] + delta(y)[1][k]) % p for k in range(d))), (p, d, Nmat)
        return True
    for p in (2, 3, 5):
        F = Field(p)
        # d=1: all N
        test_split(F, 1, [[[lam % p]] for lam in range(p)])
        # d=2: all N for p=2, a fixed list for p=3,5
        if p == 2:
            Nmats = [[[a, b], [c, d]] for a, b, c, d in itertools.product(range(p), repeat=4)]
        else:
            Nmats = [[[0, 0], [0, 0]], [[1, 0], [0, 1]], [[0, 1], [0, 0]],
                     [[0, 0], [1, 0]], [[1, 1], [0, 1]], [[0, 1], [1, 0]],
                     [[1, 2 % p], [2 % p, 1]]]
        test_split(F, 2, Nmats)
        log(f"    F_{p}: V dim 1 (all N) and dim 2 ({len(Nmats)} N): derivation "
            f"identities, exhaustive 2-local condition and non-additivity PASS")
    log("")
    log("ALL BD-75 CHECKS PASSED")
    return "\n".join(out)

if __name__ == "__main__":
    main()
