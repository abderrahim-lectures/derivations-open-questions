"""Exact symbolic checks supporting the proofs in the BD-18 report.

All computations use SymPy rational/symbolic arithmetic only.
"""
import sympy as sp


def check_laurent_witt_recurrence():
    i, j, p, k, c = sp.symbols("i j p k c", nonzero=True)

    def f(a, b):
        return (a + k - b) * (k - a) * c / (k * (a + k))

    residual = sp.factor(f(i, j) - f(j, i))
    expected = -2 * c * i * j * (i - j) / (k * (i + k) * (j + k))
    assert sp.simplify(residual - expected) == 0

    assert sp.simplify((p - j).subs({i: -k, j: -k}) - (p + k)) == 0
    assert sp.simplify((p - i - j - k).subs({i: -k, j: -k}) - (p + k)) == 0
    assert sp.simplify((i + p + k - j).subs({i: -k, j: -k}) - (p + k)) == 0

    b = sp.Function("b")
    lhs = (p - j) * b(i, j + p)
    rhs = (p - i - j - k) * b(i, j) + (i + p + k - j) * b(i, p)
    special = sp.expand((lhs - rhs).subs(p, 0))
    assert sp.simplify(special - ((i + k) * b(i, j) - (i + k - j) * b(i, 0))) == 0

    print("Laurent-Witt recurrence exact symbolic checks passed")


def check_hamiltonian_residue_form():
    for N in (2, 4):
        r = sp.symbols(f"r0:{N}")
        s = sp.symbols(f"s0:{N}")
        u = sp.symbols(f"u0:{N}")
        m = N // 2

        def symp(x, y):
            return sum(x[i + m] * y[i] - x[i] * y[i + m] for i in range(m))

        # identity behind invariance of <h_r,h_s> = delta_{r+s,0}
        # with t = -r-s: (r,s) - (s,t) = 0, using (s,s)=0.
        t = tuple(-r[i] - s[i] for i in range(N))
        val = sp.expand(symp(r, s) - symp(s, t))
        assert sp.simplify(val) == 0
        # skew-adjointness of the degree derivation ad D(u,0)
        assert sp.simplify(symp(u, r) + symp(u, tuple(-x for x in r))) == 0
        # nondegeneracy of <h_r,h_s> = delta_{r+s,0} is immediate from the basis.
    print("Hamiltonian residue-form symbolic checks passed (N=2,4)")


if __name__ == "__main__":
    check_laurent_witt_recurrence()
    check_hamiltonian_residue_form()
    print("ALL BD-18 THEORY SYMBOLIC CHECKS PASSED")
