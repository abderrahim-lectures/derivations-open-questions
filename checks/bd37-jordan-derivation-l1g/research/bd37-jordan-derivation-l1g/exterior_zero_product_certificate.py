"""Exact certificate for the BD-37 zero-product obstruction model.

No floating point and no randomness are used.  Run with:
    python3 exact_certificate.py

The algebra is the unital exterior algebra on x0,x1,x2 truncated above
degree two.  The map D:A->A* is D(a)(b)=phi(a,b), where phi has only two
nonzero basis values:
    phi(x2,x01)=-1, phi(x01,x2)=1.
"""

from itertools import combinations, product
import sympy as sp


def exterior_table(r=3, maxdeg=2):
    subsets = []
    for d in range(maxdeg + 1):
        subsets.extend(combinations(range(r), d))
    index = {s: i for i, s in enumerate(subsets)}
    n = len(subsets)
    mult = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)]
            for _ in range(n)]
    for i, A in enumerate(subsets):
        for j, B in enumerate(subsets):
            if set(A) & set(B):
                continue
            C = tuple(sorted(A + B))
            if len(C) > maxdeg:
                continue
            sign = (-1) ** sum(a > b for a in A for b in B)
            mult[i][j][index[C]] = sp.Integer(sign)
    return subsets, mult


def multiply(mult, u, v):
    n = len(u)
    out = [sp.Integer(0)] * n
    for i in range(n):
        for j in range(n):
            for k in range(n):
                out[k] += u[i] * v[j] * mult[i][j][k]
    return [sp.simplify(x) for x in out]


def term_dict(mult, n, kind, i, j, k):
    terms = {}

    def add(index, coef):
        if coef:
            terms[index] = terms.get(index, 0) + coef

    if kind == "jordan":
        # phi(ab+ba,c) - phi(a,bc+cb) - phi(b,ac+ca)
        for ell in range(n):
            add(ell * n + k, mult[i][j][ell] + mult[j][i][ell])
            add(i * n + ell, -mult[j][k][ell] - mult[k][j][ell])
            add(j * n + ell, -mult[k][i][ell] - mult[i][k][ell])
    elif kind == "derivation":
        # phi(ab,c) - phi(a,bc) - phi(b,ca)
        for ell in range(n):
            add(ell * n + k, mult[i][j][ell])
            add(i * n + ell, -mult[j][k][ell])
            add(j * n + ell, -mult[k][i][ell])
    else:
        raise ValueError(kind)
    return {idx: coef for idx, coef in terms.items() if coef}


def matrix_for(mult, n, kind, cyclic=False):
    rows = []
    for i, j, k in product(range(n), repeat=3):
        terms = term_dict(mult, n, kind, i, j, k)
        rows.append([terms.get(idx, 0) for idx in range(n * n)])
    if cyclic:
        for i in range(n):
            for j in range(i + 1, n):
                row = [sp.Integer(0)] * (n * n)
                row[i * n + j] = 1
                row[j * n + i] = 1
                rows.append(row)
    return sp.Matrix(rows)


def evaluate(terms, phi):
    return sp.simplify(sum(coef * phi[idx] for idx, coef in terms.items()))


def main():
    basis, mult = exterior_table()
    n = len(basis)
    assert n == 7
    print("Basis:", list(enumerate(basis)))

    # Independent associativity check on every basis triple.
    for i, j, k in product(range(n), repeat=3):
        ei = [sp.Integer(int(t == i)) for t in range(n)]
        ej = [sp.Integer(int(t == j)) for t in range(n)]
        ek = [sp.Integer(int(t == k)) for t in range(n)]
        left = multiply(mult, multiply(mult, ei, ej), ek)
        right = multiply(mult, ei, multiply(mult, ej, ek))
        assert left == right, (i, j, k, left, right)
    print("Associativity: all 343 basis triples verified")

    # The explicit cyclic map.
    phi = [sp.Integer(0)] * (n * n)
    i_x2 = basis.index((2,))
    i_x01 = basis.index((0, 1))
    phi[i_x2 * n + i_x01] = sp.Integer(-1)
    phi[i_x01 * n + i_x2] = sp.Integer(1)

    # Cyclicity and the linearized Jordan identity, which is equivalent to
    # the square form over characteristic zero.
    for i, j in product(range(n), repeat=2):
        assert sp.simplify(phi[i * n + j] + phi[j * n + i]) == 0
    for i, j, k in product(range(n), repeat=3):
        value = evaluate(term_dict(mult, n, "jordan", i, j, k), phi)
        assert value == 0, (i, j, k, value)
    print("Cyclic Jordan law: all 343 linearized identities verified")

    defects = {}
    for i, j, k in product(range(n), repeat=3):
        value = evaluate(term_dict(mult, n, "derivation", i, j, k), phi)
        if value:
            defects[(basis[i], basis[j], basis[k])] = value
    expected = {
        ((0,), (1,), (2,)): sp.Integer(1),
        ((0,), (2,), (1,)): sp.Integer(-1),
        ((1,), (0,), (2,)): sp.Integer(-1),
        ((1,), (2,), (0,)): sp.Integer(1),
        ((2,), (0,), (1,)): sp.Integer(1),
        ((2,), (1,), (0,)): sp.Integer(-1),
    }
    assert defects == expected, defects
    print("Nonzero derivation defects:", defects)
    print("In particular, defect(x0,x1;x2) =", defects[((0,), (1,), (2,))])

    # The zero-product hypothesis of the proved theorem fails:
    # x2*x01=x01*x2=0 but phi(x2,x01)=-1.
    zero = [sp.Integer(0)] * n
    ex2 = [sp.Integer(int(t == i_x2)) for t in range(n)]
    ex01 = [sp.Integer(int(t == i_x01)) for t in range(n)]
    assert multiply(mult, ex2, ex01) == zero
    assert multiply(mult, ex01, ex2) == zero
    assert phi[i_x2 * n + i_x01] == -1
    print("Zero-product obstruction: x2*x01=x01*x2=0, but phi(x2,x01)=-1")

    # A nonzero point derivation at the augmentation character, proving that
    # this model is NOT weakly amenable and is not a BD-37 counterexample.
    epsilon = [sp.Integer(1)] + [sp.Integer(0)] * (n - 1)
    lam = [sp.Integer(0), sp.Integer(1), sp.Integer(1), sp.Integer(1),
           sp.Integer(0), sp.Integer(0), sp.Integer(0)]

    def linear(form, vec):
        return sp.simplify(sum(form[i] * vec[i] for i in range(n)))

    for i, j in product(range(n), repeat=2):
        ei = [sp.Integer(int(t == i)) for t in range(n)]
        ej = [sp.Integer(int(t == j)) for t in range(n)]
        eij = multiply(mult, ei, ej)
        assert linear(epsilon, eij) == linear(epsilon, ei) * linear(epsilon, ej)
        assert linear(lam, eij) == (linear(lam, ei) * linear(epsilon, ej)
                                    + linear(epsilon, ei) * linear(lam, ej))
    assert any(lam)
    print("Point derivation at augmentation: verified; model is not weakly amenable")

    # Independent dimension checks for the whole solution spaces.
    for name, kind, cyclic in [
        ("Jordan", "jordan", False),
        ("cyclic Jordan", "jordan", True),
        ("derivation", "derivation", False),
        ("cyclic derivation", "derivation", True),
    ]:
        M = matrix_for(mult, n, kind, cyclic)
        print(f"{name}: rank={M.rank()}, solution dimension={n*n-M.rank()}")

    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
