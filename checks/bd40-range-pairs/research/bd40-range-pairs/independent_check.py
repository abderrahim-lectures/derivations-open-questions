#!/usr/bin/env python3
"""Exact finite-dimensional certificates for BD-40.

All structure constants and all test elements are rational.  Spectral radii are
computed from characteristic polynomials of left regular representations; for a
unital finite-dimensional algebra this representation has the same spectrum as
the element.  No floating point arithmetic or random choices are used.

Run from the project root:
    python3 .ultramath/smyct8kds/m10/bd40_finite_checks.py
"""
from fractions import Fraction
import sympy as sp

T = sp.symbols("T")
ZERO = Fraction(0)
ONE = Fraction(1)


def F(value):
    return value if isinstance(value, Fraction) else Fraction(value)


def spvec(vector):
    return sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in vector])


def fraction(value):
    value = sp.Rational(value)
    return Fraction(int(value.p), int(value.q))


class Algebra:
    def __init__(self, name, basis, products, unit, radical):
        self.name = name
        self.basis = basis
        self.n = len(basis)
        self.products = {
            (i, j): {k: F(v) for k, v in row.items()}
            for (i, j), row in products.items()
        }
        self.unit = self.elem(unit)
        self.radical = [self.elem(v) for v in radical]
        self._check_associative_and_unital()

    def elem(self, coefficients):
        assert len(coefficients) == self.n
        return tuple(F(v) for v in coefficients)

    def basis_elem(self, i):
        return tuple(ONE if i == j else ZERO for j in range(self.n))

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def scale(self, scalar, a):
        return tuple(F(scalar) * x for x in a)

    def mul(self, a, b):
        out = [ZERO] * self.n
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            for j, bj in enumerate(b):
                if bj == 0:
                    continue
                for k, value in self.products.get((i, j), {}).items():
                    out[k] += ai * bj * value
        return tuple(out)

    def comm(self, a, b):
        return self.sub(self.mul(a, b), self.mul(b, a))

    def left_matrix(self, a):
        columns = [spvec(self.mul(a, self.basis_elem(j))) for j in range(self.n)]
        return sp.Matrix.hstack(*columns)

    def charpoly(self, a):
        return sp.Poly(self.left_matrix(a).charpoly(T).as_expr(), T, domain=sp.QQ)

    def spectral_radius(self, a):
        """Exact radius; every test charpoly is required to split over Q."""
        poly = self.charpoly(a)
        roots = []
        for factor, multiplicity in poly.factor_list()[1]:
            if factor.degree() == 1:
                root = -factor.TC() / factor.LC()
                roots.extend([fraction(root)] * multiplicity)
            elif factor.degree() > 1:
                raise AssertionError(
                    f"{self.name}: non-linear exact factor {factor.as_expr()} in {poly.as_expr()}"
                )
        assert len(roots) == self.n
        return max((abs(root) for root in roots), default=ZERO)

    def in_span(self, vector, spanning_set):
        if not spanning_set:
            return all(v == 0 for v in vector)
        matrix = sp.Matrix.hstack(*[spvec(v) for v in spanning_set])
        augmented = sp.Matrix.hstack(matrix, spvec(vector))
        return matrix.rank() == augmented.rank()

    def same_span(self, left, right):
        return all(self.in_span(v, right) for v in left) and all(
            self.in_span(v, left) for v in right
        )

    def _check_associative_and_unital(self):
        for i in range(self.n):
            ei = self.basis_elem(i)
            assert self.mul(self.unit, ei) == ei
            assert self.mul(ei, self.unit) == ei
            for j in range(self.n):
                ej = self.basis_elem(j)
                for k in range(self.n):
                    ek = self.basis_elem(k)
                    assert self.mul(self.mul(ei, ej), ek) == self.mul(ei, self.mul(ej, ek))

    def dickson_radical(self):
        """Kernel of (x,y) -> Tr(L_{xy}), exact over Q (Dickson)."""
        rows = []
        for k in range(self.n):
            row = []
            for i in range(self.n):
                product = self.mul(self.basis_elem(i), self.basis_elem(k))
                row.append(self.left_matrix(product).trace())
            rows.append(row)
        return [tuple(fraction(c) for c in v) for v in sp.Matrix(rows).nullspace()]

    def check_radical(self):
        computed = self.dickson_radical()
        assert self.same_span(self.radical, computed), (self.name, self.radical, computed)
        for j in self.radical:
            for k in range(self.n):
                e = self.basis_elem(k)
                assert self.in_span(self.mul(j, e), self.radical)
                assert self.in_span(self.mul(e, j), self.radical)
        current = list(self.radical)
        for power in range(1, self.n + 2):
            if not current:
                return len(self.radical), power
            products = [self.mul(a, b) for a in current for b in self.radical]
            reduced = []
            for vector in products:
                if not self.in_span(vector, reduced):
                    reduced.append(vector)
            current = reduced
        raise AssertionError(f"{self.name}: radical not nilpotent")

    def center_basis(self):
        rows = []
        for k in range(self.n):
            e = self.basis_elem(k)
            columns = [spvec(self.comm(self.basis_elem(j), e)) for j in range(self.n)]
            rows.extend(sp.Matrix.hstack(*columns).tolist())
        return [tuple(fraction(c) for c in v) for v in sp.Matrix(rows).nullspace()]

    def multiplier_in_span(self, a, b, spanning_set):
        """Decide a = c*b with c in span(spanning_set), over Q."""
        if not spanning_set:
            return all(v == 0 for v in a)
        columns = [spvec(self.mul(c, b)) for c in spanning_set]
        matrix = sp.Matrix.hstack(*columns)
        augmented = sp.Matrix.hstack(matrix, spvec(a))
        return matrix.rank() == augmented.rank()

    def right_ideal_contains(self, a, b):
        """Decide a in b*A = {b*c}."""
        columns = [spvec(self.mul(b, self.basis_elem(j))) for j in range(self.n)]
        matrix = sp.Matrix.hstack(*columns)
        augmented = sp.Matrix.hstack(matrix, spvec(a))
        return matrix.rank() == augmented.rank()

    def certificate(self, a, b, c):
        difference = self.sub(a, self.mul(c, b))
        checks = {
            "a-cb in J": self.in_span(difference, self.radical),
            "[c,A] in J": all(
                self.in_span(self.comm(c, self.basis_elem(k)), self.radical)
                for k in range(self.n)
            ),
        }
        radius = self.spectral_radius(c)
        checks["r(c)<=1"] = radius <= 1
        assert all(checks.values()), (self.name, checks)
        return checks, radius, self.charpoly(c).as_expr()

    def witness(self, a, b, x):
        ax = self.mul(a, x)
        bx = self.mul(b, x)
        rax = self.spectral_radius(ax)
        rbx = self.spectral_radius(bx)
        assert rax > rbx, (self.name, rax, rbx)
        return rax, rbx, self.charpoly(ax).as_expr(), self.charpoly(bx).as_expr()


def matrix_algebra(name, indices):
    names = [f"E{i}{j}" for i, j in indices]
    index = {pair: k for k, pair in enumerate(indices)}
    products = {}
    for (i, j), k1 in index.items():
        for (k, l), k2 in index.items():
            if j == k and (i, l) in index:
                products[(k1, k2)] = {index[(i, l)]: ONE}
    unit = [ONE if (i, j) in indices and i == j else ZERO for i, j in indices]
    radical = []
    if name.startswith("T"):
        radical = [[ONE if i < j else ZERO for i, j in indices]]
        # Replace the single placeholder by one vector per strictly upper unit.
        radical = [
            [ONE if (i, j) == pair else ZERO for i, j in indices]
            for pair in indices
            if pair[0] < pair[1]
        ]
    return Algebra(name, names, products, unit, radical)


def direct_product(name, left, right):
    basis = [f"{name}:{s}" for s in left.basis + right.basis]
    products = {}
    for i in range(left.n):
        for j in range(left.n):
            products[(i, j)] = dict(left.products.get((i, j), {}))
    for i in range(right.n):
        for j in range(right.n):
            products[(left.n + i, left.n + j)] = {
                left.n + k: v for k, v in right.products.get((i, j), {}).items()
            }
    unit = list(left.unit) + list(right.unit)
    radical = [list(v) + [ZERO] * right.n for v in left.radical] + [
        [ZERO] * left.n + list(v) for v in right.radical
    ]
    return Algebra(name, basis, products, unit, radical)


def incidence_algebra(name, relations):
    index = {pair: k for k, pair in enumerate(relations)}
    names = [f"e_{x}{y}" for x, y in relations]
    products = {}
    for (x, y), k1 in index.items():
        for (u, v), k2 in index.items():
            if y == u and (x, v) in index:
                products[(k1, k2)] = {index[(x, v)]: ONE}
    unit = [ONE if x == y else ZERO for x, y in relations]
    radical = [
        [ONE if pair == (x, y) else ZERO for pair in relations]
        for x, y in relations
        if x != y
    ]
    return Algebra(name, names, products, unit, radical)


def build_algebras():
    c2 = Algebra(
        "C x C", ["e1", "e2"],
        {(0, 0): {0: ONE}, (1, 1): {1: ONE}},
        [1, 1], [],
    )
    dual = Algebra(
        "D=C[e]/(e^2)", ["1", "e"],
        {(0, 0): {0: ONE}, (0, 1): {1: ONE}, (1, 0): {1: ONE}},
        [1, 0], [[0, 1]],
    )
    local = Algebra(
        "Q=C[x,y]/(x,y)^2", ["1", "x", "y"],
        {
            (0, 0): {0: ONE}, (0, 1): {1: ONE}, (0, 2): {2: ONE},
            (1, 0): {1: ONE}, (2, 0): {2: ONE},
        },
        [1, 0, 0], [[0, 1, 0], [0, 0, 1]],
    )
    t2 = matrix_algebra("T2", [(1, 1), (1, 2), (2, 2)])
    m2 = matrix_algebra("M2", [(1, 1), (1, 2), (2, 1), (2, 2)])
    m2c = direct_product("M2 x C", m2, Algebra(
        "C", ["1"], {(0, 0): {0: ONE}}, [1], []
    ))
    diamond = incidence_algebra(
        "I(diamond)",
        [("a", "a"), ("b", "b"), ("c", "c"), ("d", "d"),
         ("a", "b"), ("a", "c"), ("a", "d"), ("b", "d"), ("c", "d")],
    )
    return [c2, dual, local, t2, m2, m2c, diamond]


def main():
    algebras = build_algebras()
    by_name = {a.name: a for a in algebras}
    print("BD-40 EXACT FINITE-DIMENSIONAL CERTIFICATES")
    print("\n[1] Associativity, units, and radicals (Dickson trace criterion)")
    for algebra in algebras:
        dimension, nilpotence_power = algebra.check_radical()
        print(f"  {algebra.name}: dim={algebra.n}, dim J={dimension}, J^{nilpotence_power}=0")

    # (algebra, label, a, b, holds, c if holds else witness x)
    tests = [
        ("C x C", "(1,0)<<=(1,1)", [1, 0], [1, 1], True, [1, 0]),
        ("C x C", "(2,0)<=/(1,1)", [2, 0], [1, 1], False, [1, 0]),
        ("D=C[e]/(e^2)", "1+2e <= 3+e", [1, 2], [3, 1], True, [Fraction(1, 3), 0]),
        ("D=C[e]/(e^2)", "3+e <=/(1+2e)", [3, 1], [1, 2], False, [1, 0]),
        ("D=C[e]/(e^2)", "2e <= e (radical collapse)", [0, 2], [0, 1], True, [0, 0]),
        ("Q=C[x,y]/(x,y)^2", "y <= x", [0, 0, 1], [0, 1, 0], True, [0, 0, 0]),
        ("Q=C[x,y]/(x,y)^2", "1+x <= 1+2y", [1, 1, 0], [1, 0, 2], True, [1, 0, 0]),
        ("Q=C[x,y]/(x,y)^2", "2+y <=/ 1", [2, 0, 1], [1, 0, 0], False, [1, 0, 0]),
        ("T2", "E11+2E12 <= I", [1, 2, 0], [1, 0, 1], True, [1, 0, 0]),
        ("T2", "E12+E22 <= E22", [0, 1, 1], [0, 0, 1], True, [0, 0, 1]),
        ("T2", "E22 <=/ E11", [0, 0, 1], [1, 0, 0], False, [0, 0, 1]),
        ("T2", "2E12 <= E12 (radical collapse)", [0, 2, 0], [0, 1, 0], True, [0, 0, 0]),
        ("M2", "(1/2)(E11+E12) <= E11+E12", [Fraction(1, 2), Fraction(1, 2), 0, 0],
         [1, 1, 0, 0], True, [Fraction(1, 2), 0, 0, Fraction(1, 2)]),
        ("M2", "E12 <=/ I", [0, 1, 0, 0], [1, 0, 0, 1], False, [0, 0, 1, 0]),
        ("M2", "2E12 <=/ E12", [0, 2, 0, 0], [0, 1, 0, 0], False, [0, 0, 1, 0]),
        ("M2 x C", "block central certificate", [Fraction(1, 2), 0, 0, Fraction(1, 2), 0],
         [1, 0, 0, 1, 1], True, [Fraction(1, 2), 0, 0, Fraction(1, 2), 0]),
        ("M2 x C", "second block obstruction", [Fraction(1, 2), 0, 0, Fraction(1, 2), 2],
         [1, 0, 0, 1, 1], False, [0, 0, 0, 0, 1]),
        ("I(diamond)", "e_aa+strict part <= I", [1, 0, 0, 0, 3, 4, 5, 6, 7],
         [1, 1, 1, 1, 0, 0, 0, 0, 0], True, [1, 0, 0, 0, 0, 0, 0, 0, 0]),
        ("I(diamond)", "2e_aa <=/ I", [2, 0, 0, 0, 0, 0, 0, 0, 0],
         [1, 1, 1, 1, 0, 0, 0, 0, 0], False, [1, 0, 0, 0, 0, 0, 0, 0, 0]),
    ]
    print("\n[2] Positive structural certificates and negative exact witnesses")
    for name, label, av, bv, holds, data in tests:
        algebra = by_name[name]
        a, b, datum = algebra.elem(av), algebra.elem(bv), algebra.elem(data)
        if holds:
            checks, radius, poly = algebra.certificate(a, b, datum)
            print(f"  HOLD {name}: {label}; c={data}; r(c)={radius}; chi_c(T)={poly}; {checks}")
        else:
            rax, rbx, polya, polyb = algebra.witness(a, b, datum)
            print(f"  FAIL {name}: {label}; x={data}; r(ax)={rax}>r(bx)={rbx}; "
                  f"chi_ax(T)={polya}; chi_bx(T)={polyb}")

    print("\n[3] Exact counterexamples to naive algebraic consequences")
    t2 = by_name["T2"]
    center = t2.center_basis()
    assert len(center) == 1 and t2.in_span(t2.unit, center)
    a = t2.elem([1, 0, 0])  # E11
    b = t2.unit             # I
    c = t2.elem([1, 0, 0])
    t2.certificate(a, b, c)
    assert not t2.multiplier_in_span(a, b, center)
    print("  T2: E11<=I holds, Z(T2)=C*I, but E11 is not z*I for z in Z(T2).")

    a = t2.elem([0, 1, 1])  # E12+E22
    b = t2.elem([0, 0, 1])  # E22
    t2.certificate(a, b, b)
    assert not t2.right_ideal_contains(a, b)
    assert t2.comm(a, b) != (ZERO,) * t2.n
    print(f"  T2: E12+E22<=E22, but a not in bA and ab-ba={t2.comm(a, b)} (basis E11,E12,E22).")

    local = by_name["Q=C[x,y]/(x,y)^2"]
    a = local.elem([0, 0, 1])  # y
    b = local.elem([0, 1, 0])  # x
    local.certificate(a, b, local.elem([0, 0, 0]))
    assert not local.multiplier_in_span(a, b, [local.basis_elem(i) for i in range(local.n)])
    assert not local.right_ideal_contains(a, b)
    print("  Q: y<=x holds, but y=z*x has no solution z in Q and y not in x*Q=C*x.")

    for name, av, bv in [
        ("D=C[e]/(e^2)", [0, 2], [0, 1]),
        ("T2", [0, 2, 0], [0, 1, 0]),
    ]:
        algebra = by_name[name]
        a, b = algebra.elem(av), algebra.elem(bv)
        assert a == algebra.scale(2, b)
        algebra.certificate(a, b, algebra.elem([0] * algebra.n))
        print(f"  {name}: 2b<=b holds with b nonzero radical; the unique scalar ratio is 2>1.")

    print("\nALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
