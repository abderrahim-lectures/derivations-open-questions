#!/usr/bin/env python3
"""
Exact checks for BD-56 / member m5 (direction d2).

Everything below is exact arithmetic in F_4, M_2(F_2), and finite sums.
No floating point and no randomised tests.
"""

from itertools import product

# ------------------------------------------------------------
# F_4 = F_2[w]/(w^2 + w + 1), elements encoded as 2-bit ints a+b*w.
# ------------------------------------------------------------

def f4_add(x, y):
    return x ^ y

def f4_mul(x, y):
    a, b = x & 1, (x >> 1) & 1
    c, d = y & 1, (y >> 1) & 1
    # (a+bw)(c+dw), w^2 = w+1, all mod 2
    c0 = (a*c + b*d) & 1
    c1 = (a*d + b*c + b*d) & 1
    return c0 | (c1 << 1)

F4 = list(range(4))
def f4_pow(x, n):
    r = 1
    for _ in range(n):
        r = f4_mul(r, x)
    return r

def check_f4_counterexample():
    # Field axioms (associativity/distributivity can be exhaustively checked cheaply).
    for x, y in product(F4, repeat=2):
        assert f4_add(x, y) == f4_add(y, x)
        assert f4_mul(x, y) == f4_mul(y, x)
    for x, y, z in product(F4, repeat=3):
        assert f4_mul(f4_mul(x, y), z) == f4_mul(x, f4_mul(y, z))
        assert f4_mul(x, f4_add(y, z)) == f4_add(f4_mul(x, y), f4_mul(x, z))
    assert all(f4_mul(1, x) == x for x in F4)
    assert all(f4_pow(x, 4) == x for x in F4)

    # additivity of Frobenius phi(x)=x^2
    for x, y in product(F4, repeat=2):
        assert f4_add(f4_pow(x, 2), f4_pow(y, 2)) == f4_pow(f4_add(x, y), 2)

    def phi(x):
        return f4_pow(x, 2)

    # f(X)=X^4-X is proper in the PI sense (f(1)=0).  It vanishes identically
    # on F_4.  The left-f-centralizer identity is therefore
    #   phi(0)=0 = phi(x)*x^3 - phi(x)   for every x,
    # which holds for every additive phi.  Take the Frobenius phi(x)=x^2.
    def f_proper(x):
        return f4_add(f4_pow(x, 4), x)   # subtraction = addition in char 2
    for x in F4:
        assert f_proper(x) == 0
        lhs = phi(f_proper(x))
        rhs = f4_add(f4_mul(phi(x), f4_pow(x, 3)), phi(x))
        assert lhs == rhs

    # phi is not a left centralizer: if phi(x)=a*x then x=1 forces a=1,
    # but at w=2 this fails.
    assert phi(1) == 1
    assert phi(2) != 2
    print("F4 proper left-centralizer counterexample: PASS")
    print("  w=2 satisfies w^2=w+1; f(X)=X^4-X vanishes on F_4; phi(x)=x^2.")
    print("  phi(f(x))=0=phi(x)x^3+phi(x) for all x, but phi(w)=w+1 != w.")

# ------------------------------------------------------------
# M_2(F_2): elements are rows (a,b,c,d) of 2x2 matrices over F_2.
# ------------------------------------------------------------

ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 1)
E11 = (1, 0, 0, 0)
E12 = (0, 1, 0, 0)
E21 = (0, 0, 1, 0)
E22 = (0, 0, 0, 1)
BASIS = [E11, E12, E21, E22]
M2 = list(product([0, 1], repeat=4))

def m_add(x, y):
    return tuple(a ^ b for a, b in zip(x, y))

def m_scale(bit, x):
    return x if (bit & 1) else ZERO

def m_mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return ((a*e + b*g) & 1,
            (a*f + b*h) & 1,
            (c*e + d*g) & 1,
            (c*f + d*h) & 1)

def m_pow(x, n):
    r = ONE
    for _ in range(n):
        r = m_mul(r, x)
    return r

def m_is_scalar(x):
    a, b, c, d = x
    return b == 0 and c == 0 and a == d

def m_from_basis_coeffs(coeffs):
    r = ZERO
    for coeff, b in zip(coeffs, BASIS):
        if coeff:
            r = m_add(r, b)
    return r

def check_m2_nonproper_f_hom():
    # f(X)=X+2 X^2.  In characteristic 2 this is the identity function.
    def f(x):
        return m_add(x, m_scale(0, m_pow(x, 2)))  # 2 mod 2 = 0

    # Additive alpha: alpha((a,b,c,d)) = (0,a,0,0) = a*E12.
    def alpha(x):
        return (0, x[0], 0, 0)

    # (Sanity: alpha is E12 times the top-left entry; it is F_2-linear.)
    for x in M2:
        assert alpha(x) == (ZERO if x[0] == 0 else E12)
    for x, y in product(M2, repeat=2):
        assert alpha(m_add(x, y)) == m_add(alpha(x), alpha(y))
    for x in M2:
        assert alpha(f(x)) == f(alpha(x))

    # Enumerate all F_2-linear maps M_2(F_2) -> M_2(F_2) which are ring
    # homomorphisms or antihomomorphisms.  A linear map is fixed by the
    # images of the four basis matrices.
    homs = []
    antihoms = []
    for images in product(M2, repeat=4):
        def sigma(z, images=images):
            out = ZERO
            for bit, img in zip(z, images):
                if bit:
                    out = m_add(out, img)
            return out
        ok_hom = True
        ok_anti = True
        for i in range(4):
            for j in range(4):
                lhs = sigma(m_mul(BASIS[i], BASIS[j]))
                if lhs != m_mul(images[i], images[j]):
                    ok_hom = False
                if lhs != m_mul(images[j], images[i]):
                    ok_anti = False
        if ok_hom:
            homs.append(images)
        if ok_anti:
            antihoms.append(images)

    # Deduplicate sigma lists by their tuple of images (already unique).
    print("M2(F2) nonproper counterexample:")
    print("  ring homomorphisms (including zero):", len(homs))
    print("  ring antihomomorphisms (including zero):", len(antihoms))
    print("  distinct hom-or-antihom maps:", len(set(homs) | set(antihoms)))

    # All additive mu: M_2(F_2) -> C = F_2 are F_2-linear functionals,
    # determined by four coefficients in F_2.
    def mu_value(mask, z):
        return sum(((mask >> i) & 1) * z[i] for i in range(4)) & 1

    sigma_images_list = list(set(homs) | set(antihoms))
    representation_exists = False
    for images in sigma_images_list:
        def sigma(z, images=images):
            out = ZERO
            for bit, img in zip(z, images):
                if bit:
                    out = m_add(out, img)
            return out
        for lam in (0, 1):
            for mask in range(16):
                ok = True
                for x in BASIS:
                    mu = mu_value(mask, x)
                    rhs = m_add(m_scale(lam, sigma(x)), m_scale(mu, ONE))
                    if alpha(x) != rhs:
                        ok = False
                        break
                if ok:
                    representation_exists = True
                    break
            if representation_exists:
                break
        if representation_exists:
            break
    assert not representation_exists

    # Also alpha(I)=E12 proves non-scalar obstruction directly.
    assert alpha(ONE) == E12 and not m_is_scalar(alpha(ONE))
    print("  alpha(E11)=E12, alpha(other basis)=0: additive, preserves X+2X^2.")
    print("  Exhaustive standard-form search: no lambda*sigma+mu*I representation. PASS")

def check_m2_derivation_scalar():
    # f(X,Y)=X^3+Y^3, natural occurrence-wise derivative, delta=identity.
    # In char 2, 3=1, so D=3 gives (D-1)*1=2=0.
    def f(x, y):
        return m_add(m_pow(x, 3), m_pow(y, 3))

    def deriv(x, y):
        # sum over the three positions in X^3 and three in Y^3, with delta=id
        def d3(z):
            return m_add(m_add(m_mul(z, m_mul(z, z)),
                               m_mul(z, m_mul(z, z))),
                         m_mul(m_mul(z, z), z))
        return m_add(d3(x), d3(y))

    for x, y in product(M2, repeat=2):
        assert deriv(x, y) == m_add(m_pow(x, 3), m_pow(y, 3))
        assert deriv(x, y) == f(x, y)  # delta=id on f(x,y)

    assert (3 - 1) % 2 == 0
    assert (2 - 1) % 2 != 0

    # Exhaustively enumerate all F_2-linear derivations of M_2(F_2).
    derivations = []
    for images in product(M2, repeat=4):
        def d(z, images=images):
            out = ZERO
            for bit, img in zip(z, images):
                if bit:
                    out = m_add(out, img)
            return out
        ok = True
        for i in range(4):
            for j in range(4):
                lhs = d(m_mul(BASIS[i], BASIS[j]))
                rhs = m_add(m_mul(images[i], BASIS[j]),
                            m_mul(BASIS[i], images[j]))
                if lhs != rhs:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            derivations.append(images)

    # Can delta=id be written as lambda*id+d+mu with lambda=0, d a
    # derivation and mu:M_2(F_2)->F_2 scalar?  This would require id(x)-d(x)
    # to be scalar for every basis element x.
    identities_as_deriv_plus_central = 0
    for images in derivations:
        def d(z, images=images):
            out = ZERO
            for bit, img in zip(z, images):
                if bit:
                    out = m_add(out, img)
            return out
        if all(m_is_scalar(m_add(x, d(x))) for x in BASIS):
            identities_as_deriv_plus_central += 1
    assert identities_as_deriv_plus_central == 0

    print("M2(F2) derivation degree-sharpness check: PASS")
    print("  f=X^3+Y^3, delta=id is an f-derivation; D-1=2=0 in F_2, but m-1=1 != 0.")
    print("  F_2-linear derivations found:", len(derivations),
          "; representations id=d+central:", identities_as_deriv_plus_central)

def check_polarisation_sample():
    # f(X,Y)=X^2 Y + Y X^2, multidegree (2,1), D=3.
    def f(x, y):
        x2 = m_pow(x, 2)
        return m_add(m_mul(x2, y), m_mul(y, x2))

    def finite_difference(u, v, z):
        # Delta_{u,v} in X, and Y replaced by z; r=(2,1).
        # subsets of two X increments: {u,v} +, {u} -, {v} -, empty +
        val = f(m_add(u, v), z)
        val = m_add(val, f(u, z))
        val = m_add(val, f(v, z))
        val = m_add(val, f(ZERO, z))
        return val

    def g(u, v, z):
        return m_add(m_mul(m_add(m_mul(u, v), m_mul(v, u)), z),
                     m_mul(z, m_add(m_mul(u, v), m_mul(v, u))))

    for u, v, z in product(M2, repeat=3):
        assert finite_difference(u, v, z) == g(u, v, z)

    # g is multilinear in the three displayed variables over F_2, and its
    # nonzero words have coefficient 1.
    print("Multidegree polarization finite-difference check on M2(F2): PASS")
    print("  Delta_(u,v) (X^2Y+YX^2)|_{X=u,v,Y=z} = (uv+vu)z + z(uv+vu).")

if __name__ == "__main__":
    check_f4_counterexample()
    check_m2_nonproper_f_hom()
    check_m2_derivation_scalar()
    check_polarisation_sample()
    print("ALL EXACT CHECKS PASSED")
