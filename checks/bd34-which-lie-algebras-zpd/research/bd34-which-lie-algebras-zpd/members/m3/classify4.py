#!/usr/bin/env python3
"""List of 4-dimensional complex Lie algebras from Burde-Steinhoff Lemma 3,
with exact zpd tests over finite prime fields."""
from zpd import zpd_check


def blank(n=4):
    return [[[0] * n for _ in range(n)] for _ in range(n)]


def setb(mult, i, j, vec, p):
    mult[i][j] = [v % p for v in vec]
    mult[j][i] = [(-v) % p for v in vec]


def basis_vec(n, idx, coeff, p):
    v = [0] * n
    v[idx] = coeff % p
    return v


def C4(p):
    return blank()


def n3C(p):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0], p)
    return m


def r2C2(p):
    m = blank()
    setb(m, 0, 1, [1, 0, 0, 0], p)
    return m


def r3C(p):
    m = blank()
    setb(m, 0, 1, [0, 1, 0, 0], p)
    setb(m, 0, 2, [0, 1, 1, 0], p)
    return m


def r3lamC(lam, p):
    m = blank()
    setb(m, 0, 1, [0, 1, 0, 0], p)
    setb(m, 0, 2, [0, 0, lam % p, 0], p)
    return m


def r2r2(p):
    m = blank()
    setb(m, 0, 1, [1, 0, 0, 0], p)
    setb(m, 2, 3, [0, 0, 1, 0], p)
    return m


def sl2C(p):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0], p)
    setb(m, 0, 2, [-2 % p, 0, 0, 0], p)
    setb(m, 1, 2, [0, 2, 0, 0], p)
    return m


def n4(p):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0], p)
    setb(m, 0, 2, [0, 0, 0, 1], p)
    return m


def g1(alpha, p):
    m = blank()
    setb(m, 0, 1, [0, 1, 0, 0], p)
    setb(m, 0, 2, [0, 0, 1, 0], p)
    setb(m, 0, 3, [0, 0, 0, alpha % p], p)
    return m


def g2(alpha, beta, p):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0], p)
    setb(m, 0, 2, [0, 0, 0, 1], p)
    setb(m, 0, 3, [0, alpha % p, -beta % p, 1], p)
    return m


def g3(alpha, p):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0], p)
    setb(m, 0, 2, [0, 0, 0, 1], p)
    setb(m, 0, 3, [0, alpha % p, alpha % p, 0], p)
    return m


def g4(p):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0], p)
    setb(m, 0, 2, [0, 0, 0, 1], p)
    setb(m, 0, 3, [0, 1, 0, 0], p)
    return m


def g5(p):
    inv3 = pow(3, p - 2, p)
    m = blank()
    setb(m, 0, 1, [0, inv3, 1, 0], p)
    setb(m, 0, 2, [0, 0, inv3, 0], p)
    setb(m, 0, 3, [0, 0, 0, inv3], p)
    return m


def g6(p):
    m = blank()
    setb(m, 0, 1, [0, 1, 0, 0], p)
    setb(m, 0, 2, [0, 0, 1, 0], p)
    setb(m, 0, 3, [0, 0, 0, 2], p)
    setb(m, 1, 2, [0, 0, 0, 1], p)
    return m


def g7(p):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0], p)
    setb(m, 0, 2, [0, 1, 0, 0], p)
    setb(m, 1, 2, [0, 0, 0, 1], p)
    return m


def g8(alpha, p):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0], p)
    setb(m, 0, 2, [0, -alpha % p, 1, 0], p)
    setb(m, 0, 3, [0, 0, 0, 1], p)
    setb(m, 1, 2, [0, 0, 0, 1], p)
    return m


def jacobi_ok(m, p):
    n = len(m)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                # [[ei,ej],ek]+[[ej,ek],ei]+[[ek,ei],ej]
                def br(a, b):
                    return [sum(m[a][b][t] * c for t, c in enumerate(x)) for x in []]
                # easier coordinate
                s = [0] * n
                for a, b, c in [(i, j, k), (j, k, i), (k, i, j)]:
                    v = m[a][b]
                    for t in range(n):
                        if v[t]:
                            w = m[t][c]
                            for r in range(n):
                                s[r] = (s[r] + v[t] * w[r]) % p
                if any(s):
                    return False
    return True


def suite(p, verbose=True):
    tests = [
        ("C4", C4(p)),
        ("n3+C", n3C(p)),
        ("r2+C2", r2C2(p)),
        ("r3+C", r3C(p)),
        ("r3,lam=1+C", r3lamC(1, p)),
        ("r3,lam=2+C", r3lamC(2, p)),
        ("r3,lam=-1+C", r3lamC(-1, p)),
        ("r3,lam=0+C", r3lamC(0, p)),
        ("r2+r2", r2r2(p)),
        ("sl2+C", sl2C(p)),
        ("n4", n4(p)),
    ]
    for a in [1, 2, 3, -1, -2, 4]:
        tests.append((f"g1({a})", g1(a, p)))
    for a, b in [(1, 0), (1, 1), (2, 1), (0, 0), (-1, 0), (1, -2)]:
        tests.append((f"g2({a},{b})", g2(a, b, p)))
    for a in [1, 2, -1]:
        tests.append((f"g3({a})", g3(a, p)))
    tests.append(("g4", g4(p)))
    if p != 3:
        tests.append(("g5", g5(p)))
    tests.append(("g6", g6(p)))
    tests.append(("g7", g7(p)))
    for a in [0, 1, 2, -1, -2, 3]:
        tests.append((f"g8({a})", g8(a, p)))

    out = []
    for name, m in tests:
        if not jacobi_ok(m, p):
            out.append((name, "JACOBI_FAIL", None, None))
            if verbose:
                print(name, "JACOBI_FAIL")
            continue
        zpd, dm, dk, _, _ = zpd_check(m, p)
        out.append((name, zpd, dm, dk))
        if verbose:
            print(f"{name:14s} zpd={zpd!s:5s} dimM={dm} dimK={dk}")
    return out


if __name__ == "__main__":
    import sys
    ps = [int(x) for x in sys.argv[1:]] or [5, 7]
    for p in ps:
        print("==== p =", p)
        suite(p)
