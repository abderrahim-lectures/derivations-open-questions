#!/usr/bin/env python3
"""
Exact checks for register item BD-40 (spectral-radius domination).

Setting.  For a complex Banach algebra A (unital unless stated) and a,b in A,
write a <= b when r(a x) <= r(b x) for all x in A, where r is the spectral
radius.  This script checks, with exact rational arithmetic only:

  1. the finite-dimensional classification theorem on a list of explicitly
     presented finite-dimensional complex algebras A:
        a <= b  iff  there is c in A with r(c) <= 1, [c,A] subset J,
                    and a - c b in J,
     where J = rad(A) (unital case) or J = rad(A#) inside A (nonunital case).

     For an affirmative pair the script verifies the algebraic certificate c:
     a - c b in J, all commutators [c,e_i] in J, and r(c) <= 1.
     For a negative pair the script verifies an exact witness x with
     r(a x) > r(b x), by exact characteristic polynomials.

  2. the radical J of each displayed algebra, computed from the exact trace
     form Tr(L_{x y}) = 0 (Dickson's criterion, characteristic zero), checked
     to be a two-sided nilpotent ideal, together with its dimension.

  3. exact witness computations for counterexamples to naive statements.

All arithmetic uses fractions / SymPy rational numbers.  No floating point and
no random choices are used.  Run from the project root:
    python3 research/bd40-range-pairs/check_bd40.py
"""
from fractions import Fraction
import sys
import sympy as sp

QQ = sp.QQ
z = sp.symbols("z")


def to_sp(v):
    return sp.Matrix([sp.Rational(c.numerator, c.denominator) for c in v])


def frac(v):
    return Fraction(int(sp.numer(v)), int(sp.denom(v)))


class Alg:
    def __init__(self, name, basis, prods):
        """basis: list of names; prods: dict (i,j)->dict(k->int/Fraction)."""
        self.name = name
        self.basis = basis
        self.n = len(basis)
        self.prods = {}
        for i in range(self.n):
            for j in range(self.n):
                row = prods.get((i, j), {})
                self.prods[(i, j)] = {k: Fraction(val) for k, val in row.items()}
        self.unit = {}
        self._check_associative()

    def _check_associative(self):
        # verify (e_i e_j) e_k = e_i (e_j e_k) on basis triples
        n = self.n
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    left = self.mul(self.basis_elem(i), self.mul(self.basis_elem(j), self.basis_elem(k)))
                    right = self.mul(self.mul(self.basis_elem(i), self.basis_elem(j)), self.basis_elem(k))
                    if left != right:
                        raise AssertionError(f"{self.name}: associativity fails on {i},{j},{k}")

    def basis_elem(self, i):
        v = [Fraction(0)] * self.n
        v[i] = Fraction(1)
        return tuple(v)

    def elem(self, coeffs):
        if len(coeffs) != self.n:
            raise ValueError("bad length")
        return tuple(Fraction(c) for c in coeffs)

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def scale(self, lam, a):
        return tuple(Fraction(lam) * x for x in a)

    def mul(self, a, b):
        out = [Fraction(0)] * self.n
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            for j, bj in enumerate(b):
                if bj == 0:
                    continue
                coeff = ai * bj
                for k, val in self.prods[(i, j)].items():
                    out[k] += coeff * val
        return tuple(out)

    def comm(self, a, b):
        return self.sub(self.mul(a, b), self.mul(b, a))

    def left_matrix(self, a):
        cols = []
        for j in range(self.n):
            cols.append(to_sp(self.mul(a, self.basis_elem(j))))
        return sp.Matrix.hstack(*cols)

    def right_matrix(self, a):
        cols = []
        for j in range(self.n):
            cols.append(to_sp(self.mul(self.basis_elem(j), a)))
        return sp.Matrix.hstack(*cols)

    def radical_basis(self):
        """Basis of the Jacobson radical via Dickson's trace criterion:
        x in J iff Tr(L_{x y}) = 0 for all y.  Exact over Q."""
        n = self.n
        rows = []
        for k in range(n):
            row = []
            for i in range(n):
                e_ik = self.mul(self.basis_elem(i), self.basis_elem(k))
                row.append(self.left_matrix(e_ik).trace())
            rows.append(row)
        E = sp.Matrix(rows)
        ns = E.nullspace()
        basis = []
        for v in ns:
            basis.append(tuple(frac(c) for c in v))
        return basis

    def in_span(self, v, basis):
        if not basis:
            return all(c == 0 for c in v)
        M = sp.Matrix.hstack(*[to_sp(b) for b in basis])
        rank1 = M.rank()
        vv = sp.Matrix.hstack(M, to_sp(v))
        return vv.rank() == rank1

    def check_ideal_nilpotent(self, J):
        # closure under left and right multiplication by all basis elements
        for j in J:
            for k in range(self.n):
                e = self.basis_elem(k)
                if not self.in_span(self.mul(j, e), J):
                    return False, "right ideal failure"
                if not self.in_span(self.mul(e, j), J):
                    return False, "left ideal failure"
        # nilpotence of finite-dimensional ideal
        # power basis P_m = span of products of m elements of J
        P = [tuple(Fraction(1) if i == j else Fraction(0) for i in range(self.n))
             for j in range(self.n) if False]  # empty start
        # J^1 = J; J^{m+1} = span(J^m * J)
        cur = list(J)
        for m in range(1, self.n + 2):
            if not cur:
                return True, f"J^{m}=0"
            nxt_basis = []
            # generate all products of current basis with J basis, collect
            for a in cur:
                for b in J:
                    nxt_basis.append(self.mul(a, b))
            # reduce to independent basis
            reduced = []
            for v in nxt_basis:
                if not self.in_span(v, reduced):
                    reduced.append(v)
            cur = reduced
        return False, "no nilpotence exponent <= dim+1"

    def factor_roots_rational(self, u):
        """Return list of roots (as Fractions) of the characteristic polynomial
        of left multiplication by u, when it splits over Q.  Raise otherwise."""
        M = self.left_matrix(u)
        cp = M.charpoly().as_poly(domain=QQ)
        facs = cp.factor_list()
        roots = []
        for poly, exp in facs[1]:
            if poly.degree() == 0:
                continue
            if poly.degree() != 1:
                raise AssertionError(
                    f"{self.name}: charpoly has irreducible factor of degree {poly.degree()}: {poly}"
                )
            # poly = a*z + b
            a = poly.LC()
            b = poly.TC()
            root = -b / a
            for _ in range(exp):
                roots.append(frac(root))
        return roots

    def r_exact(self, u):
        roots = self.factor_roots_rational(u)
        if not roots:
            return Fraction(0)
        return max(abs(x) for x in roots)

    def solve_for_multiplier(self, a, b):
        """Decide whether there is z in A with z*b = a (exact linear system)."""
        Rb = self.right_matrix(b)
        target = to_sp(a)
        aug = sp.Matrix.hstack(Rb, target)
        if aug.rank() == Rb.rank():
            # produce one solution if consistent
            sol = Rb.gauss_jordan_solve(target)[0]
            return True, tuple(frac(c) for c in sol)
        return False, None

    def check_structural(self, a, b, c, J):
        checks = {}
        checks["a - c*b in J"] = self.in_span(self.sub(a, self.mul(c, b)), J)
        checks["[c, A] subset J"] = all(
            self.in_span(self.comm(c, self.basis_elem(k)), J) for k in range(self.n)
        )
        rc = self.r_exact(c)
        checks["r(c) <= 1"] = (rc <= 1)
        return all(checks.values()), checks, rc

    def check_witness(self, a, b, x):
        ax = self.mul(a, x)
        bx = self.mul(b, x)
        rax = self.r_exact(ax)
        rbx = self.r_exact(bx)
        return rax > rbx, rax, rbx

    def describe(self):
        J = self.radical_basis()
        ok, msg = self.check_ideal_nilpotent(J)
        if not ok:
            raise AssertionError(f"{self.name}: radical check failed: {msg}")
        return J, msg


def prod_table_from(edge_products, n):
    return edge_products


def build_algebras():
    algs = []

    # C
    a = Alg("C", ["1"], {(0, 0): {0: 1}})
    algs.append(a)

    # C x C
    a = Alg("C x C", ["e1", "e2"], {(0, 0): {0: 1}, (1, 1): {1: 1}})
    algs.append(a)

    # dual numbers D = C[e]/(e^2)
    prods = {}
    for i in range(2):
        for j in range(2):
            if i == 0 and j == 0:
                prods[(i, j)] = {0: 1}
            elif i == 0 and j == 1:
                prods[(i, j)] = {1: 1}
            elif i == 1 and j == 0:
                prods[(i, j)] = {1: 1}
            # e*e = 0
    algs.append(Alg("D = C[e]/(e^2)", ["1", "e"], prods))

    # Q = C[x,y]/(x,y)^2
    prods = {}
    for i in range(3):
        for j in range(3):
            if i == 0:
                prods[(i, j)] = {j: 1}
            elif j == 0:
                prods[(i, j)] = {i: 1}
    algs.append(Alg("Q = C[x,y]/(x,y)^2", ["1", "x", "y"], prods))

    # T2 upper triangular 2x2
    # basis E11, E12, E22 ; Eij Ekl = delta_jk E_il
    names = ["E11", "E12", "E22"]
    idx = {(1, 1): 0, (1, 2): 1, (2, 2): 2}
    prods = {}
    for (i, j), k1 in idx.items():
        for (l, m), k2 in idx.items():
            if j == l and (i, m) in idx:
                prods[(k1, k2)] = {idx[(i, m)]: 1}
    algs.append(Alg("T2 = upper triangular 2x2", names, prods))

    # M2 full matrix algebra
    names = ["E11", "E12", "E21", "E22"]
    idx = {(1, 1): 0, (1, 2): 1, (2, 1): 2, (2, 2): 3}
    prods = {}
    for (i, j), k1 in idx.items():
        for (l, m), k2 in idx.items():
            if j == l:
                prods[(k1, k2)] = {idx[(i, m)]: 1}
    algs.append(Alg("M2(C)", names, prods))

    # M2(C) x C, basis E11,E12,E21,E22,1_C
    names = ["E11", "E12", "E21", "E22", "c"]
    idx = {(1, 1): 0, (1, 2): 1, (2, 1): 2, (2, 2): 3}
    prods = {}
    for (i, j), k1 in idx.items():
        for (l, m), k2 in idx.items():
            if j == l:
                prods[(k1, k2)] = {idx[(i, m)]: 1}
    prods[(4, 4)] = {4: 1}
    algs.append(Alg("M2(C) x C", names, prods))

    # nonunital N = span{E11, E12} inside M2
    names = ["E11", "E12"]
    idx = {(1, 1): 0, (1, 2): 1}
    prods = {}
    for (i, j), k1 in idx.items():
        for (l, m), k2 in idx.items():
            if j == l and (i, m) in idx:
                prods[(k1, k2)] = {idx[(i, m)]: 1}
    algs.append(Alg("N = span{E11,E12} (nonunital)", names, prods))

    # T3 upper triangular 3x3
    names = []
    idx = {}
    for i in range(1, 4):
        for j in range(i, 4):
            idx[(i, j)] = len(names)
            names.append(f"E{i}{j}")
    prods = {}
    for (i, j), k1 in idx.items():
        for (l, m), k2 in idx.items():
            if j == l and (i, m) in idx:
                prods[(k1, k2)] = {idx[(i, m)]: 1}
    algs.append(Alg("T3 = upper triangular 3x3", names, prods))

    # incidence algebra of the 4-element diamond poset:
    # elements 0,1 minimal below 2,3; 1<2,1<3,2<3? use a < b,d; a < c,d; b<d; c<d
    # labels a,b,c,d with a<b<d, a<c<d, b,c incomparable.
    rel = [( 'a','a'),('b','b'),('c','c'),('d','d'),
           ('a','b'),('a','c'),('a','d'),('b','d'),('c','d')]
    names = [f"e_{x}{y}" for (x, y) in rel]
    idx = {pair: k for k, pair in enumerate(rel)}
    prods = {}
    for (x, y), k1 in idx.items():
        for (u, v), k2 in idx.items():
            if y == u and (x, v) in idx:
                prods[(k1, k2)] = {idx[(x, v)]: 1}
    algs.append(Alg("I(diamond) incidence algebra", names, prods))

    return algs


def main():
    print("=" * 72)
    print("BD-40 exact finite-dimensional checks")
    print("=" * 72)

    algs = build_algebras()
    by_name = {a.name: a for a in algs}

    print("\n[1] Radicals by Dickson's trace criterion Tr(L_{xy}) = 0")
    radicals = {}
    for A in algs:
        J, msg = A.describe()
        radicals[A.name] = J
        # basis names of J extracted from coordinates when possible
        print(f"  {A.name:38s} dim={A.n}  dim J={len(J):2d}  nilpotence: {msg}")
        # verify radical is proper unless A has dimension 0
    print("  All radical bases verified as two-sided nilpotent ideals.")

    def find(prefix):
        for A in algs:
            if A.name.startswith(prefix):
                return A
        raise KeyError(prefix)

    # Pair certificates.
    # Each entry: (algebra prefix, label, a, b, holds, data)
    # holds=True: data is certificate c; holds=False: data is witness x.
    tests = []

    C = find("C x C") if False else find("C")
    tests.append(("C", "a=1,b=2 holds", [1], [2], True, [Fraction(1, 2)]))
    tests.append(("C", "a=2,b=1 fails", [2], [1], False, [1]))

    C2 = find("C x C")
    tests.append(("C x C", "(1,0) <= (1,1)", [1, 0], [1, 1], True, [1, 0]))
    tests.append(("C x C", "(2,0) <= (1,1) fails", [2, 0], [1, 1], False, [1, 0]))

    D = find("D =")
    tests.append(("D =", "e <= 1", [0, 1], [1, 0], True, [0, 0]))
    tests.append(("D =", "1 <= e fails", [1, 0], [0, 1], False, [1, 0]))
    tests.append(("D =", "1+2e <= 3+e", [1, 2], [3, 1], True, [Fraction(1, 3), 0]))
    tests.append(("D =", "3+e <= 1+2e fails", [3, 1], [1, 2], False, [1, 0]))

    Q = find("Q =")
    tests.append(("Q =", "y <= x (radical freedom; a not in bA)", [0, 0, 1], [0, 1, 0], True, [0, 0, 0]))
    tests.append(("Q =", "1+x <= 1+2y", [1, 1, 0], [1, 0, 2], True, [1, 0, 0]))
    tests.append(("Q =", "2+y <= 1 fails", [2, 0, 1], [1, 0, 0], False, [1, 0, 0]))
    tests.append(("Q =", "y <= 0 (nonzero in radical)", [0, 0, 1], [0, 0, 0], True, [0, 0, 0]))

    tests.append(("Q =", "y <= x and z*x=y has no solution", [0, 0, 1], [0, 1, 0], True, [0, 0, 0]))

    # dual numbers: ratio 2 in the radical still satisfies the relation
    tests.append(("D =", "2e <= e (scalar ratio 2 in radical)", [0, 2], [0, 1], True, [0, 0]))
    tests.append(("D =", "e <= 2e", [0, 1], [0, 2], True, [0, 0]))

    T2 = find("T2 =")
    # basis E11, E12, E22
    tests.append(("T2 =", "2E12 <= E12 (ratio 2 in radical)", [0, 2, 0], [0, 1, 0], True, [0, 0, 0]))
    tests.append(("T2 =", "E12+E22 <= E22 (noncommuting)", [0, 1, 1], [0, 0, 1], True, [0, 0, 1]))
    tests.append(("T2 =", "E11+2E12 <= I", [1, 2, 0], [1, 0, 1], True, [1, 0, 0]))
    tests.append(("T2 =", "E12 <= E11", [0, 1, 0], [1, 0, 0], True, [0, 0, 0]))
    tests.append(("T2 =", "E22 <= E11 fails", [0, 0, 1], [1, 0, 0], False, [0, 0, 1]))
    tests.append(("T2 =", "E11 <= E12 fails", [1, 0, 0], [0, 1, 0], False, [1, 0, 0]))
    tests.append(("T2 =", "2I <= I fails", [2, 0, 2], [1, 0, 1], False, [1, 0, 1]))

    M2 = find("M2(")
    # basis E11,E12,E21,E22
    tests.append(("M2(", "E11 <= E11", [1, 0, 0, 0], [1, 0, 0, 0], True, [1, 0, 0, 1]))
    tests.append(("M2(", "2E11 <= E11 fails", [2, 0, 0, 0], [1, 0, 0, 0], False, [1, 0, 0, 0]))
    tests.append(("M2(", "E11 <= I fails; nilpotent witness",
                  [1, 0, 0, 0], [1, 0, 0, 1], False, [1, 1, -1, -1]))
    tests.append(("M2(", "E12 <= I fails", [0, 1, 0, 0], [1, 0, 0, 1], False, [0, 0, 1, 0]))
    tests.append(("M2(", "E11 <= E11+E12 fails",
                  [1, 0, 0, 0], [1, 1, 0, 0], False, [-1, 0, 1, 0]))
    tests.append(("M2(", "2E12 <= E12 fails", [0, 2, 0, 0], [0, 1, 0, 0], False, [0, 0, 1, 0]))
    tests.append(("M2(", "0 <= E11", [0, 0, 0, 0], [1, 0, 0, 0], True, [0, 0, 0, 0]))

    M2C = find("M2(C) x C")
    # basis E11,E12,E21,E22,c
    tests.append(("M2(C) x C", "((1/2)I2,0) <= (I2,1)",
                  [Fraction(1,2), 0, 0, Fraction(1,2), 0],
                  [1, 0, 0, 1, 1], True,
                  [Fraction(1,2), 0, 0, Fraction(1,2), 0]))
    tests.append(("M2(C) x C", "((1/2)I2,2) <= (I2,1) fails",
                  [Fraction(1,2), 0, 0, Fraction(1,2), 2],
                  [1, 0, 0, 1, 1], False, [0, 0, 0, 0, 1]))

    N = find("N =")
    # basis E11,E12
    tests.append(("N =", "E11+E12 <= E11 (nonunital)", [1, 1], [1, 0], True, [1, 0]))
    tests.append(("N =", "E11 <= E11+E12 (nonunital)", [1, 0], [1, 1], True, [1, 0]))
    tests.append(("N =", "E12 <= E11", [0, 1], [1, 0], True, [0, 0]))
    tests.append(("N =", "E11 <= E12 fails", [1, 0], [0, 1], False, [1, 0]))
    tests.append(("N =", "E12 <= 0", [0, 1], [0, 0], True, [0, 0]))

    T3 = find("T3 =")
    # basis E11,E12,E13,E22,E23,E33
    tests.append(("T3 =", "E11+5E13 <= I", [1, 0, 5, 0, 0, 0], [1, 0, 0, 1, 0, 1], True, [1, 0, 0, 0, 0, 0]))
    tests.append(("T3 =", "E13 <= I (radical)", [0, 0, 1, 0, 0, 0], [1, 0, 0, 1, 0, 1], True, [0, 0, 0, 0, 0, 0]))
    tests.append(("T3 =", "E11 <= E22 fails", [1, 0, 0, 0, 0, 0], [0, 0, 0, 1, 0, 0], False, [1, 0, 0, 0, 0, 0]))

    I4 = find("I(diamond)")
    # choose a = 2*e_aa , b = sum of diagonals; fails at character a
    # basis order: e_aa,e_bb,e_cc,e_dd,e_ab,e_ac,e_ad,e_bd,e_cd
    b_diag = [1, 1, 1, 1, 0, 0, 0, 0, 0]
    a_bad = [2, 0, 0, 0, 0, 0, 0, 0, 0]
    tests.append(("I(diamond)", "2 e_aa <= I fails", a_bad, b_diag, False, [1, 0, 0, 0, 0, 0, 0, 0, 0]))
    a_ok = [1, 0, 0, 0, 3, 4, 5, 6, 7]
    tests.append(("I(diamond)", "e_aa+strict part <= I", a_ok, b_diag, True, [1, 0, 0, 0, 0, 0, 0, 0, 0]))

    print("\n[2] Exact pair certificates and counterexample witnesses")
    count_hold = 0
    count_fail = 0
    for prefix, label, av, bv, holds, data in tests:
        A = find(prefix)
        a = A.elem(av)
        b = A.elem(bv)
        J = radicals[A.name]
        if holds:
            c = A.elem(data)
            ok, details, rc = A.check_structural(a, b, c, J)
            if not ok:
                raise AssertionError(f"{A.name}: {label}: structural certificate failed: {details}")
            print(f"  [HOLD] {A.name:38s} {label:42s} cert c={data} r(c)={rc} checks={details}")
            count_hold += 1
        else:
            x = A.elem(data)
            ok, rax, rbx = A.check_witness(a, b, x)
            if not ok:
                raise AssertionError(f"{A.name}: {label}: witness failed: r(ax)={rax}, r(bx)={rbx}")
            print(f"  [FAIL] {A.name:38s} {label:42s} witness x={data} r(ax)={rax} > r(bx)={rbx}")
            count_fail += 1

    print("\n[3] No central multiplier and no left-ideal membership in Q")
    Q = find("Q =")
    a_y = Q.elem([0, 0, 1])
    b_x = Q.elem([0, 1, 0])
    sol_ok, sol = Q.solve_for_multiplier(a_y, b_x)
    if sol_ok:
        raise AssertionError("Q: unexpected multiplier y = z x")
    # bA = column space of left multiplication by b
    Lb = Q.left_matrix(b_x)
    in_bA = Q.in_span(a_y, [tuple(frac(Lb[i, j]) for i in range(Q.n)) for j in range(Q.n)])
    if in_bA:
        raise AssertionError("Q: unexpected y in bA")
    print("  Q = C[x,y]/(x,y)^2: y <= x holds, but the system z*x = y has no solution z in Q,")
    print("  and y is not in x*Q = span{x}; so a <= b does not imply a = z b with z in Z(A), nor a in bA.")

    # C[-1,1] counterexample is infinite-dimensional: its proof is in the report.
    # Check the analogous finite exact statement in T2: E11+2E12 <= I with noncentral certificate E11.
    T2 = find("T2 =")
    a_t = T2.elem([1, 2, 0]); b_t = T2.elem([1, 0, 1]); c_t = T2.elem([1, 0, 0])
    central_ok = all(T2.comm(c_t, T2.basis_elem(k)) == tuple(Fraction(0) for _ in range(T2.n)) for k in range(T2.n))
    if central_ok:
        raise AssertionError("T2: certificate unexpectedly central")
    print("  T2(C): E11+2E12 <= I has certificate c=E11 which is NOT central in T2(C),")
    print("  only central modulo rad(T2)=span{E12}; the central-multiplier statement fails here.")

    # T2 noncommuting example: a=E12+E22, b=E22
    a_nc = T2.elem([0, 1, 1])
    b_nc = T2.elem([0, 0, 1])
    ab = T2.mul(a_nc, b_nc); ba = T2.mul(b_nc, a_nc)
    comm_nonzero = (ab != ba)
    Lb_nc = T2.left_matrix(b_nc)
    cols = [tuple(frac(Lb_nc[i, j]) for i in range(T2.n)) for j in range(T2.n)]
    in_bA = T2.in_span(a_nc, cols)
    if not (comm_nonzero and not in_bA):
        raise AssertionError("T2 noncommuting example failed")
    print("  T2(C): a=E12+E22 <= b=E22, but ab != ba and a is not in bA = span{E22}.")
    print("        (ab = E12+E22, ba = E22, ab-ba = E12; the difference lies in rad(T2).)")

    print("\n[4] Exact statements checked")
    print(f"  positive pairs with verified structural certificate: {count_hold}")
    print(f"  negative pairs with exact witness r(ax) > r(bx)   : {count_fail}")
    print("\nALL BD40 EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
