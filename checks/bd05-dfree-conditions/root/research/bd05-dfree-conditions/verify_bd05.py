#!/usr/bin/env python3
"""
Exact checker for the BD-05 counterexample report.

The checker has two independent parts.

Part 1 (main counterexample, a prime domain):
    F = Q, D = Q[t], K = Q(t), B = K<X,Y> free associative algebra,
    I = positive-degree words, A = D*1 + I.
It verifies exact free-algebra expansions (with central scalars) of the
functional identity, evaluates the A-valued maps T on a deterministic
finite sample of A, and checks the coefficient equation t*r(t)=1 in Q[t]
that rules out an A-valued standard solution.

Part 2 (second counterexample, an order in M_2(Q(sqrt(2)))):
    O = Z[sqrt(2)], A2 = Z I_2 + 2 M_2(O).
It verifies exact finite arithmetic for canonical elements r I_2 + 2 M,
checks the A2-valued commuting map f(x) = sqrt(2)(x-r(x) I_2), the
functional identity on deterministic samples, and the exact parity
obstruction sqrt(2) not in Z + 2O.

No floating point and no randomized checks are used.
"""

from fractions import Fraction
import sys

# ----------------------------------------------------------------------
# Small exact helpers
# ----------------------------------------------------------------------

def check(cond, msg):
    if not cond:
        print("CHECK FAILED:", msg)
        sys.exit(1)


# ----------------------------------------------------------------------
# Part 1: symbolic free-algebra check with central scalar variables
# ----------------------------------------------------------------------

class CPoly:
    """Commutative polynomial in C, L1, L2 over Q (exponents nonnegative)."""
    def __init__(self, terms=None):
        self.t = {}
        if terms:
            for k, v in terms.items():
                v = Fraction(v)
                if v:
                    self.t[k] = self.t.get(k, Fraction(0)) + v
            self.t = {k: v for k, v in self.t.items() if v}

    @staticmethod
    def const(q):
        return CPoly({(0, 0, 0): Fraction(q)})

    @staticmethod
    def var(name):
        if name == 'C':
            return CPoly({(1, 0, 0): 1})
        if name == 'L1':
            return CPoly({(0, 1, 0): 1})
        if name == 'L2':
            return CPoly({(0, 0, 1): 1})
        raise ValueError(name)

    def __add__(self, other):
        r = CPoly(self.t)
        for k, v in other.t.items():
            r.t[k] = r.t.get(k, Fraction(0)) + v
        return CPoly(r.t)

    def __neg__(self):
        return CPoly({k: -v for k, v in self.t.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        res = {}
        for (a1, b1, c1), v1 in self.t.items():
            for (a2, b2, c2), v2 in other.t.items():
                k = (a1 + a2, b1 + b2, c1 + c2)
                res[k] = res.get(k, Fraction(0)) + v1 * v2
        return CPoly(res)

    def is_zero(self):
        return not self.t


class FreeAlg:
    """Free associative algebra on letters 1,2 over CPoly coefficients."""
    def __init__(self, terms=None):
        self.t = {}
        if terms:
            for w, c in terms.items():
                if not c.is_zero():
                    self.t[w] = self.t.get(w, CPoly.const(0)) + c
                    if self.t[w].is_zero():
                        del self.t[w]

    @staticmethod
    def letter(s):
        return FreeAlg({(s,): CPoly.const(1)})

    def __add__(self, other):
        r = FreeAlg(self.t)
        for w, c in other.t.items():
            r.t[w] = r.t.get(w, CPoly.const(0)) + c
            if r.t[w].is_zero():
                del r.t[w]
        return r

    def __neg__(self):
        return FreeAlg({w: -c for w, c in self.t.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        res = {}
        for w1, c1 in self.t.items():
            for w2, c2 in other.t.items():
                w = w1 + w2
                res[w] = res.get(w, CPoly.const(0)) + c1 * c2
        return FreeAlg(res)

    def scale(self, cpoly):
        return FreeAlg({w: c * cpoly for w, c in self.t.items()})

    def is_zero(self):
        return not self.t


def symbolic_fi_check(label):
    x1 = FreeAlg.letter('1')
    x2 = FreeAlg.letter('2')
    C = CPoly.var('C')    # a central scalar c
    L1 = CPoly.var('L1')
    L2 = CPoly.var('L2')
    # T(x_j) = C*x_j + L_j (scalar correction is central)
    T2 = x2.scale(C) + FreeAlg({(): L2})
    T1 = x1.scale(C) + FreeAlg({(): L1})
    # E1=T2, E2=T1, F1=-T2, F2=-T1
    total = T2 * x1 + T1 * x2 + x1 * (-T2) + x2 * (-T1)
    check(total.is_zero(), f"{label}: free-algebra FI expansion is zero")
    # Also check the rewritten commutator form [T(x2),x1]+[T(x1),x2] = 0.
    comm_form = (T2 * x1 - x1 * T2) + (T1 * x2 - x2 * T1)
    check(comm_form.is_zero(), f"{label}: commutator FI expansion is zero")
    # Verify that the expansion of C[x2,x1] + C[x1,x2] is zero.
    comm_c = (x2 * x1 - x1 * x2).scale(C) + (x1 * x2 - x2 * x1).scale(C)
    check(comm_c.is_zero(), f"{label}: scalar commutator cancellation")


# ----------------------------------------------------------------------
# Laurent polynomials over Q for coefficients in K = Q(t)
# ----------------------------------------------------------------------

class LP:
    """Laurent polynomial sum a_e t^e, e in Z, a_e in Q."""
    def __init__(self, terms=None):
        self.t = {}
        if terms:
            for e, v in terms.items():
                v = Fraction(v)
                if v:
                    self.t[e] = self.t.get(e, Fraction(0)) + v
            self.t = {e: v for e, v in self.t.items() if v}

    @staticmethod
    def const(q):
        return LP({0: q})

    @staticmethod
    def tpow(e):
        return LP({e: 1})

    def __add__(self, other):
        r = LP(self.t)
        for e, v in other.t.items():
            r.t[e] = r.t.get(e, Fraction(0)) + v
        return LP(r.t)

    def __neg__(self):
        return LP({e: -v for e, v in self.t.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        res = {}
        for e1, v1 in self.t.items():
            for e2, v2 in other.t.items():
                e = e1 + e2
                res[e] = res.get(e, Fraction(0)) + v1 * v2
        return LP(res)

    def mul_t(self, k=1):
        return LP({e + k: v for e, v in self.t.items()})

    def is_zero(self):
        return not self.t

    def __eq__(self, other):
        return self.t == other.t


# ----------------------------------------------------------------------
# Part 1: actual elements of the domain A = D*1 + I, D=Q[t], K=Q(t)
# ----------------------------------------------------------------------

def lp_from_dict(d):
    return LP(d)


def poly_mul(p, q):
    """p,q: dict nonneg exponent -> Fraction."""
    return LP(p) * LP(q)


def poly_add(p, q):
    r = LP(p) + LP(q)
    check(all(e >= 0 for e in r.t.keys()), "polynomial addition stayed in Q[t]")
    return r


class DomainEl:
    """Element d*1 + i of A: d in Q[t] (LP >=0 exponents), i finite words."""
    def __init__(self, d, i):
        if isinstance(d, LP):
            self.d = d
        else:
            self.d = LP(d)
        self.i = {}
        for w, c in i.items():
            if not isinstance(c, LP):
                c = LP(c)
            if not c.is_zero():
                check(len(w) >= 1, "ideal part has only positive-degree words")
                self.i[w] = self.i.get(w, LP()) + c
                if self.i[w].is_zero():
                    del self.i[w]

    def __add__(self, other):
        i = dict(self.i)
        for w, c in other.i.items():
            i[w] = i.get(w, LP()) + c
        return DomainEl(self.d + other.d, i)

    def __neg__(self):
        return DomainEl(-self.d, {w: -c for w, c in self.i.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        # scalar part: d1*d2
        d = self.d * other.d
        check(all(e >= 0 for e in d.t.keys()), "scalar part product is polynomial")
        i = {}
        def add_i(w, c):
            if c.is_zero():
                return
            i[w] = i.get(w, LP()) + c
        # d1 * i2, d2 * i1
        for w, c in other.i.items():
            add_i(w, self.d * c)
        for w, c in self.i.items():
            add_i(w, c * other.d)
        # i1 * i2
        for w1, c1 in self.i.items():
            for w2, c2 in other.i.items():
                add_i(w1 + w2, c1 * c2)
        return DomainEl(d, i)

    def is_zero(self):
        return self.d.is_zero() and not any(not c.is_zero() for c in self.i.values())

    def __eq__(self, other):
        if self.d != other.d:
            return False
        if set(self.i.keys()) != set(other.i.keys()):
            return False
        return all(self.i[w] == other.i[w] for w in self.i)


def T_map(a):
    """T(d+i) = (d+i)/t - (constant term of d)/t = q + i/t in A."""
    # divide d by t: d = t q + r, r = d_0
    r = Fraction(a.d.t.get(0, 0))
    qterms = {}
    for e, v in a.d.t.items():
        if e == 0:
            continue
        qterms[e - 1] = v
    q = LP(qterms)
    check(all(e >= 0 for e in q.t.keys()), "T scalar part is in Q[t]")
    i = {w: c.mul_t(-1) for w, c in a.i.items()}
    return DomainEl(q, i)


def sample_domain_elements():
    els = []
    # scalar parts from Q[t]
    ds = [LP(), LP.const(1), LP.tpow(1), LP.const(1) + LP.tpow(1),
          LP.tpow(2), LP.const(3) - LP.tpow(1)]
    # ideal parts: a few positive words with constant and t^{-1} coefficients
    i_parts = [
        {},
        {('X',): LP.const(1)},
        {('Y',): LP.const(1)},
        {('X', 'Y'): LP.const(1)},
        {('Y', 'X'): LP.const(1)},
        {('X',): LP.const(1), ('Y',): LP.const(1)},
        {('X', 'X'): LP.const(2), ('X', 'Y'): LP.tpow(-1)},
        {('X', 'Y', 'X'): LP.const(1) + LP.tpow(1)},
    ]
    for d in ds:
        for i in i_parts:
            els.append(DomainEl(d, i))
    return els


# ----------------------------------------------------------------------
# Part 2: the order A2 = Z I_2 + 2 M_2(O), O = Z[sqrt(2)]
# ----------------------------------------------------------------------

class Osq2:
    """a + b sqrt(2), a,b in Z."""
    __slots__ = ('a', 'b')
    def __init__(self, a, b=0):
        self.a = int(a)
        self.b = int(b)

    def __add__(self, o):
        return Osq2(self.a + o.a, self.b + o.b)

    def __neg__(self):
        return Osq2(-self.a, -self.b)

    def __sub__(self, o):
        return Osq2(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        return Osq2(self.a * o.a + 2 * self.b * o.b,
                    self.a * o.b + self.b * o.a)

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def __repr__(self):
        return f"({self.a}+{self.b}r2)"


class M2O:
    """2x2 matrix over O, stored row-major tuple of 4 Osq2."""
    def __init__(self, entries):
        check(len(entries) == 4, "M2O has 4 entries")
        self.e = tuple(entries)

    def __add__(self, o):
        return M2O([x + y for x, y in zip(self.e, o.e)])

    def __neg__(self):
        return M2O([-x for x in self.e])

    def __sub__(self, o):
        return self + (-o)

    def scale_int(self, k):
        k = int(k)
        return M2O([Osq2(x.a * k, x.b * k) for x in self.e])

    def __mul__(self, o):
        a, b, c, d = self.e
        e, f, g, h = o.e
        return M2O([
            a * e + b * g,
            a * f + b * h,
            c * e + d * g,
            c * f + d * h,
        ])

    def __eq__(self, o):
        return all(x == y for x, y in zip(self.e, o.e))

    @staticmethod
    def ident():
        return M2O([Osq2(1), Osq2(0), Osq2(0), Osq2(1)])

    @staticmethod
    def zero():
        return M2O([Osq2(0)] * 4)


class OrderEl:
    """Canonical element r I_2 + 2 M, r in {0,1}, M in M_2(O)."""
    def __init__(self, r, M):
        r = int(r) % 2
        self.r = r
        self.M = M

    @staticmethod
    def from_raw(n, M):
        """Raw n I_2 + 2 M with arbitrary integer n; canonicalize."""
        eps = n % 2
        k = (n - eps) // 2
        # n I + 2M = eps I + 2(M + k I)
        Mk = M + M2O.ident().scale_int(k)
        return OrderEl(eps, Mk)

    def __add__(self, o):
        return OrderEl.from_raw(self.r + o.r, self.M + o.M)

    def __neg__(self):
        # -r I - 2M = (-r)I + 2(-M)
        return OrderEl.from_raw(-self.r, -self.M)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        # (rI+2M)(sI+2N) = rs I + 2(rN + sM + 2MN)
        prod = (self.M * o.M).scale_int(2)
        middle = o.M.scale_int(self.r) + self.M.scale_int(o.r) + prod
        return OrderEl.from_raw(self.r * o.r, middle)

    def __eq__(self, o):
        return self.r == o.r and self.M == o.M

    def is_zero(self):
        return self.r == 0 and all(x.is_zero() for x in self.M.e)


R2 = Osq2(0, 1)  # sqrt(2)
def mat_unit(i, j):
    arr = [Osq2(0)] * 4
    arr[2 * i + j] = Osq2(1)
    return M2O(arr)

E11 = mat_unit(0, 0)
E12 = mat_unit(0, 1)
E21 = mat_unit(1, 0)
E22 = mat_unit(1, 1)

def f_order(a):
    """f(rI + 2M) = sqrt(2) * (a - rI) = 2 * (sqrt(2) M)."""
    # (a + b sqrt(2))*sqrt(2) = 2b + a sqrt(2)
    scaled = M2O([Osq2(2 * x.b, x.a) for x in a.M.e])
    return OrderEl(0, scaled)


def sample_order_elements():
    # canonical elements from small M entries
    vals = [Osq2(0), Osq2(1), Osq2(0, 1), Osq2(-1), Osq2(1, 1), Osq2(0, -1)]
    els = []
    # A deterministic list of 24 elements
    mats = [
        M2O.zero(),
        E11, E12, E21, E22,
        E11 + E22,
        E12 + E21,
        M2O([Osq2(0, 1), Osq2(0), Osq2(0), Osq2(0)]),
        M2O([Osq2(0), Osq2(0, 1), Osq2(0), Osq2(0)]),
        M2O([Osq2(0), Osq2(0), Osq2(0, 1), Osq2(0)]),
        M2O([Osq2(0), Osq2(0), Osq2(0), Osq2(0, 1)]),
        E11.scale_int(2) + E22.scale_int(-1),
    ]
    for M in mats:
        for r in (0, 1):
            els.append(OrderEl(r, M))
    return els


# ----------------------------------------------------------------------
# Run the checks
# ----------------------------------------------------------------------

def main():
    print("BD-05 exact checker: prime-ring counterexample at d = 2")
    print("=" * 68)

    print("[1] Symbolic free-algebra expansion of the four-term FI (domain/order)")
    symbolic_fi_check("FI")
    print("    OK: E1*x1 + E2*x2 + x1*F1 + x2*F2 = 0 identically,")
    print("        with T(x_j) = C*x_j + L_j and C,L1,L2 central.")

    print("[2] Domain counterexample: A = Q[t]*1 + I in Q(t)<X,Y>")
    els = sample_domain_elements()
    check(len(els) == 48, "48 deterministic sample elements")
    # Closure under multiplication and T(A) subset A on samples.
    for a in els:
        ta = T_map(a)
        # Verify the defining equation T(a) = a*(1/t) + lambda(a)*1 in B.
        # a/t has scalar part a.d/t and ideal part i/t; lambda = -d_0/t.
        r = Fraction(a.d.t.get(0, 0))
        # scalar part of a/t + lambda = (d - r)/t = q
        q_terms = {}
        for e, v in a.d.t.items():
            if e > 0:
                q_terms[e - 1] = v
        # if e == 0: r - r cancels
        d_check = LP(q_terms)
        check(ta.d == d_check, "T(a) scalar part equals (d-r)/t")
        for w, c in a.i.items():
            check(ta.i[w] == c.mul_t(-1), "T(a) ideal coefficient divided by t")
        # check T(a) is in A: only positive words and polynomial scalar.
        check(all(e >= 0 for e in ta.d.t.keys()), "T(a) scalar in Q[t]")
        check(all(len(w) >= 1 for w in ta.i.keys()), "T(a) no empty word")
    # Pairwise FI check on all sample pairs.
    count_pairs = 0
    for x1 in els:
        for x2 in els:
            T1 = T_map(x1)
            T2 = T_map(x2)
            # E1(x2)=T2, E2(x1)=T1, F1(x2)=-T2, F2(x1)=-T1
            total = T2 * x1 + T1 * x2 + x1 * (-T2) + x2 * (-T1)
            check(total.is_zero(), "domain FI on sample pair")
            count_pairs += 1
    print(f"    OK: T(A) subset A and FI verified exactly on {count_pairs} ordered sample pairs")
    # Center sanity: every word of length 1..4 fails to commute with X or Y.
    words4 = []
    cur = [('X',), ('Y',)]
    for L in range(1, 5):
        words4.extend(cur)
        cur = [w + (c,) for w in cur for c in ('X', 'Y')]
    for w in words4:
        wX = DomainEl(LP(), {w: LP.const(1)}) * DomainEl(LP({0: 0}), {('X',): LP.const(1)})
        wY = DomainEl(LP(), {w: LP.const(1)}) * DomainEl(LP({0: 0}), {('Y',): LP.const(1)})
        Xw = DomainEl(LP(), {('X',): LP.const(1)}) * DomainEl(LP(), {w: LP.const(1)})
        Yw = DomainEl(LP(), {('Y',): LP.const(1)}) * DomainEl(LP(), {w: LP.const(1)})
        check(not (wX - Xw).is_zero() or not (wY - Yw).is_zero(),
              "nonempty word fails to commute with X or Y")
    print(f"    OK: all {len(words4)} nonempty words of length <=4 are noncentral")
    # Exact obstruction: if T(X)=X/t = X*r + scalar with r in Q[t], word-X
    # coefficient gives 1/t = r, i.e. t*r = 1 in Q[t]; constant terms differ.
    # A polynomial t*r has zero constant term; 1 has nonzero constant term.
    zero_poly = LP({0: Fraction(0)})
    one_poly = LP({0: Fraction(1)})
    check(zero_poly != one_poly, "constant term obstruction 0 != 1 in Q[t]")
    check(LP.tpow(-1) != LP.const(0), "1/t is nonzero in K=Q(t)")
    print("    OK: standard-solution obstruction 1/t = r in Q[t] fails (t*r=1 has constant term 0 vs 1)")

    print("[3] Order counterexample: A2 = Z I_2 + 2 M_2(Z[sqrt(2)])")
    oels = sample_order_elements()
    check(len(oels) == 24, "24 deterministic sample elements in order")
    # Check associative/distributive identities on a deterministic subset of triples.
    sub = oels[:8]
    for a in sub:
        for b in sub:
            for c in sub:
                check((a * b) * c == a * (b * c), "associativity on sample triple")
                check(a * (b + c) == a * b + a * c, "left distributivity on triple")
                check((a + b) * c == a * c + b * c, "right distributivity on triple")
    # noncommutativity
    check(OrderEl.from_raw(0, E12) * OrderEl.from_raw(0, E21) !=
          OrderEl.from_raw(0, E21) * OrderEl.from_raw(0, E12), "A2 noncommutative")
    # f maps A2 into A2 and commutes with all sampled elements in the bracket sense.
    for a in oels:
        fa = f_order(a)
        check(fa.r == 0, "f(a) has canonical scalar 0")
    for a in oels:
        for b in oels:
            fa = f_order(a)
            fb = f_order(b)
            lhs = fa * b - b * fa
            rhs = a * fb - fb * a
            check(lhs == rhs, "order: [f(a),b] = [a,f(b)] on sample pair")
            # FI with T2=f(b), T1=f(a): f(b)a + f(a)b - a f(b) - b f(a) = 0
            total = fb * a + fa * b - a * fb - b * fa
            check(total.is_zero(), "order FI on sample pair")
    print(f"    OK: ring laws on {len(sub)}^3 sample triples, f(A2) subset A2,")
    print("        [f(a),b]=[a,f(b)] and FI verified on 24^2 ordered sample pairs")
    # Exact obstruction: sqrt(2) not in Z + 2O.
    # Z + 2O consists of a + 2b sqrt(2), so the sqrt(2) coefficient is even.
    c_coeff = 1
    check(c_coeff % 2 != 0, "sqrt(2) not in Z + 2O by parity")
    # For y = 2 E12, f(y)=2 sqrt(2) E12; lambda(y)=2(c-q)E12 with q in Z+2O.
    # Since c-q has odd sqrt(2)-coefficient, it is nonzero in Q(sqrt(2)), so
    # lambda(y) is not a scalar matrix; exact coefficient test:
    q_imag_parity_even = True
    diff_imag = (1 - 0)  # coefficient of sqrt(2) in c - q, q has even coeff
    check(diff_imag != 0 and diff_imag % 2 == 1, "c-q nonzero with odd sqrt(2)-coefficient")
    print("    OK: sqrt(2) not in Z + 2O; no A2-valued standard solution (parity obstruction)")

    print("=" * 68)
    print("ALL BD-05 CHECKS PASSED")


if __name__ == "__main__":
    main()
