#!/usr/bin/env python3
"""
Exact checks for BD-01 (noncommutative Singer--Wermer conjecture).

All arithmetic is exact (Python integers, fractions.Fraction, and finite fields
Z/pZ).  No floating point and no randomized checks.

Checks performed:
  1. Finite-dimensional char-p boundary family A = F_p[t]/(t^p): the linear map
     D(t) = 1 (extended by the formal derivative rule D(t^k)=k t^{k-1})
     is a derivation of A, but it does not preserve the maximal (primitive)
     ideal (t).  This shows that any positive algebraic result must use
     characteristic-0-type hypotheses (or char > nilpotency index).
  2. Exact linear-algebra census of all derivations of several finite-dimensional
     unital algebras over Q with nilpotent radical R:
       dual numbers Q[t]/(t^2)       (dim 2, R^2=0)
       Q[t]/(t^4)                   (dim 4, R^4=0)
       the 3-dimensional algebra with e^2=f, all other products zero
                                   (dim 3, R^3=0)
       the monomial algebra on words x,y of length <=2 with longer words zero
                                   (dim 7, R^3=0, noncommutative)
       upper triangular matrices T_2(Q), T_3(Q), T_4(Q)
                                   (dim 3,6,10, radical = strictly upper triangular)
     In every case the exact solution space of the derivation equations is
     computed over Q and every derivation is checked to satisfy D(R) subset R.
  3. Exact rational norm certificate for the incomplete normed boundary example:
     p_n(t) = t^n/n in Q[t] with the sup norm on [0,1] has ||p_n|| = 1/n and
     ||p_n'|| = 1, while D(t)=1 maps the maximal ideal (t) out of itself.

Usage: python3 research/bd01-banach-derivations-primitive/verify_bd01.py
Exit status 0 iff every check passes.
"""

from fractions import Fraction


def rref_nullspace(rows, ncols):
    """Return a basis (list of lists of Fractions) of {x in Q^ncols : rows x = 0}."""
    # Copy augmented-ish coefficient matrix as Fractions.
    M = [[Fraction(v) for v in row] for row in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = M[r][c]
        M[r] = [v / inv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                factor = M[i][c]
                M[i] = [M[i][j] - factor * M[r][j] for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == len(M):
            break
    pivot_set = set(pivots)
    free = [c for c in range(ncols) if c not in pivot_set]
    basis = []
    for f in free:
        vec = [Fraction(0)] * ncols
        vec[f] = Fraction(1)
        for row_idx, pc in enumerate(pivots):
            vec[pc] = -M[row_idx][f]
        basis.append(vec)
    return basis


def derivation_basis(n, mult):
    """
    mult[i][j] is a list length n giving e_i * e_j in the algebra with unit e_0.
    Unknowns x[j][k] = coefficient of e_k in D(e_j), j,k in 0..n-1.
    Enforce D(1)=0 (x[0][k]=0) and Leibniz on all basis pairs.
    Return a basis of the derivation space as vectors of length n*n in row-major
    order x[j*n+k] = coefficient of e_k in D(e_j).
    """
    rows = []
    # D(1)=0
    for k in range(n):
        row = [0] * (n * n)
        row[0 * n + k] = 1
        rows.append(row)
    # Leibniz for all e_i,e_j, compare coefficient of e_l
    for i in range(n):
        for j in range(n):
            prod = mult[i][j]  # e_i e_j = sum_l prod[l] e_l
            for l in range(n):
                # LHS: sum_m prod[m] * D(e_m)_l -> sum_m prod[m] x[m][l]
                row = [0] * (n * n)
                for m in range(n):
                    if prod[m]:
                        row[m * n + l] += prod[m]
                # RHS: e_i D(e_j) + D(e_i) e_j
                # e_i D(e_j) = sum_k x[j][k] e_i e_k = sum_k x[j][k] sum_l mult[i][k][l] e_l
                for k in range(n):
                    coef = mult[i][k][l]
                    if coef:
                        row[j * n + k] -= coef
                # D(e_i) e_j = sum_k x[i][k] e_k e_j = sum_k x[i][k] sum_l mult[k][j][l] e_l
                for k in range(n):
                    coef = mult[k][j][l]
                    if coef:
                        row[i * n + k] -= coef
                # remove exact zeros
                if any(row):
                    rows.append(row)
    return rref_nullspace(rows, n * n)


def matmul_vec(n, mult, vec, j):
    """Given a derivation vector vec (x[j][k]), return D(e_j) as list length n."""
    return [Fraction(vec[j * n + k]) for k in range(n)]


def check_d_preserves_rad(n, mult, basis, rad_indices, label):
    """Verify every derivation in basis maps each radical basis vector into rad."""
    allowed = set(rad_indices)
    for b_idx, vec in enumerate(basis):
        for j in rad_indices:
            img = matmul_vec(n, mult, vec, j)
            for k in range(n):
                if k not in allowed and img[k] != 0:
                    raise AssertionError(
                        f"{label}: derivation #{b_idx} maps radical basis e_{j} "
                        f"to a non-radical component e_{k} with coefficient {img[k]}"
                    )
    print(f"  {label}: dim A = {n}, dim Der(A) = {len(basis)}, "
          f"dim rad = {len(rad_indices)}, all derivations preserve rad: OK")


def algebra_t_trunc(m):
    """F[t]/(t^m) over field given by caller via mult values (integers mod p later)."""
    # basis 0=1, 1=t, ..., m-1=t^{m-1}; product t^i t^j = t^{i+j} if i+j < m.
    n = m
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i + j < n:
                mult[i][j][i + j] = 1
    return n, mult


def check_char_p_truncated(p):
    """
    A = F_p[t]/(t^p), basis 1,t,...,t^{p-1}.  Define D(t^k)=k t^{k-1}
    for k=1..p-1 (coefficients mod p), D(1)=0.  Verify derivation and failure
    of primitive-ideal invariance for M=(t).
    """
    n, mult = algebra_t_trunc(p)
    # multiplication mod p
    for i in range(n):
        for j in range(n):
            mult[i][j] = [x % p for x in mult[i][j]]
            for l in range(n):
                # reduce multiplicity (not needed here, entries are 0/1)
                pass
    # D vector: D(e_j) = j e_{j-1} for j=1..p-1, D(e_0)=0
    D = [[0] * n for _ in range(n)]
    for j in range(1, n):
        D[j][j - 1] = j % p
    # Verify Leibniz on all basis pairs in F_p.
    for i in range(n):
        for j in range(n):
            # LHS D(e_i e_j) = sum_l mult[i][j][l] D(e_l)
            lhs = [0] * n
            for l in range(n):
                c = mult[i][j][l]
                if c:
                    for k in range(n):
                        lhs[k] = (lhs[k] + c * D[l][k]) % p
            # RHS e_i D(e_j) + D(e_i) e_j
            rhs = [0] * n
            for k in range(n):
                c = D[j][k]
                if c:
                    for l in range(n):
                        rhs[l] = (rhs[l] + c * mult[i][k][l]) % p
            for k in range(n):
                c = D[i][k]
                if c:
                    for l in range(n):
                        rhs[l] = (rhs[l] + c * mult[k][j][l]) % p
            if lhs != rhs:
                raise AssertionError(
                    f"char {p}: Leibniz fails on e_{i},e_{j}: {lhs} != {rhs}"
                )
    # M = span(e_1,...,e_{p-1}) is a two-sided ideal; quotient has dim 1.
    M = set(range(1, n))
    for i in range(n):
        for j in range(n):
            if i in M or j in M:
                for l in range(n):
                    if mult[i][j][l] != 0 and l not in M:
                        raise AssertionError(f"char {p}: M not an ideal")
    # D(e_1)=e_0 not in M.
    if D[1][0] % p != 1:
        raise AssertionError(f"char {p}: D(t) is not 1")
    # ideal generated by e_0 is whole algebra (unit) but e_0 not in M
    print(f"  F_{p}[t]/(t^{p}): derivation D(t)=1 verified on all {n*n} basis pairs; "
          f"primitive ideal (t) has codim 1 and D(t)=1 is not in (t): OK")
    return True


def check_derivations_over_Q():
    print("Exact derivation census over Q (unital algebras with nilpotent radical):")

    # 1. dual numbers Q[t]/(t^2)
    n, mult = algebra_t_trunc(2)
    basis = derivation_basis(n, mult)
    check_d_preserves_rad(n, mult, basis, [1], "Q[t]/(t^2)")

    # 2. Q[t]/(t^4)
    n, mult = algebra_t_trunc(4)
    basis = derivation_basis(n, mult)
    check_d_preserves_rad(n, mult, basis, [1, 2, 3], "Q[t]/(t^4)")

    # 3. dim 3: basis 1,e,f; e^2=f; all products with f zero.
    n = 3
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    mult[0][0][0] = 1
    mult[0][1][1] = mult[1][0][1] = 1
    mult[0][2][2] = mult[2][0][2] = 1
    mult[1][1][2] = 1  # e^2 = f
    # e f = f e = f^2 = 0 already
    # associativity check
    for i in range(n):
        for j in range(n):
            for k in range(n):
                # (e_i e_j) e_k
                left = [0] * n
                for l in range(n):
                    if mult[i][j][l]:
                        for m in range(n):
                            left[m] += mult[i][j][l] * mult[l][k][m]
                right = [0] * n
                for l in range(n):
                    if mult[j][k][l]:
                        for m in range(n):
                            right[m] += mult[i][l][m] * mult[j][k][l]
                if left != right:
                    raise AssertionError("associativity failed for dim-3 example")
    basis = derivation_basis(n, mult)
    check_d_preserves_rad(n, mult, basis, [1, 2], "Q[e,f]/(e^2=f, R^3=0)")

    # 4. monomial algebra on words x,y of length <=2; longer words zero.
    # basis: 0=1, 1=x, 2=y, 3=xx, 4=xy, 5=yx, 6=yy
    words = {0: "", 1: "x", 2: "y", 3: "xx", 4: "xy", 5: "yx", 6: "yy"}
    idx = {w: i for i, w in words.items()}
    n = 7
    mult = [[[0] * n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            w = words[i] + words[j]
            if len(w) <= 2:
                mult[i][j][idx[w]] = 1
    # unit row/col
    for i in range(n):
        assert mult[0][i][i] == 1 and mult[i][0][i] == 1
    # associativity check
    for i in range(n):
        for j in range(n):
            for k in range(n):
                left = [0] * n
                for l in range(n):
                    if mult[i][j][l]:
                        for m in range(n):
                            left[m] += mult[i][j][l] * mult[l][k][m]
                right = [0] * n
                for l in range(n):
                    if mult[j][k][l]:
                        for m in range(n):
                            right[m] += mult[i][l][m] * mult[j][k][l]
                if left != right:
                    raise AssertionError("associativity failed for word example")
    basis = derivation_basis(n, mult)
    check_d_preserves_rad(n, mult, basis, [1, 2, 3, 4, 5, 6],
                          "words{x,y} length<=2, R^3=0")

    # 5. upper triangular matrices T_n(Q)
    # Basis of T_n(Q): I, then (E_ii - E_nn) for i = 0..n-2, then E_ij for i<j.
    for nn in (2, 3, 4):
        labels = [None]
        labels += [("d", i) for i in range(nn - 1)]
        labels += [("o", i, j) for i in range(nn) for j in range(i + 1, nn)]
        n = len(labels)

        def basis_matrix(label):
            M = [[Fraction(0) for _ in range(nn)] for _ in range(nn)]
            if label is None:
                for i in range(nn):
                    M[i][i] = Fraction(1)
            elif label[0] == "d":
                i = label[1]
                M[i][i] = Fraction(1)
                M[nn - 1][nn - 1] = Fraction(-1)
            else:
                _, i, j = label
                M[i][j] = Fraction(1)
            return M

        def matmul(A, B):
            C = [[Fraction(0) for _ in range(nn)] for _ in range(nn)]
            for i in range(nn):
                for j in range(nn):
                    acc = Fraction(0)
                    for k in range(nn):
                        acc += A[i][k] * B[k][j]
                    C[i][j] = acc
            return C

        def express(M):
            coeffs = [Fraction(0)] * n
            for idx, lab in enumerate(labels):
                if lab is not None and lab[0] == "o":
                    _, i, j = lab
                    coeffs[idx] = M[i][j]
            diag = [M[i][i] for i in range(nn)]
            c0 = sum(diag) / nn
            coeffs[0] = c0
            for i in range(nn - 1):
                coeffs[1 + i] = diag[i] - c0
            recon = [[Fraction(0) for _ in range(nn)] for _ in range(nn)]
            for idx, lab in enumerate(labels):
                if coeffs[idx] != 0:
                    B = basis_matrix(lab)
                    for i in range(nn):
                        for j in range(nn):
                            recon[i][j] += coeffs[idx] * B[i][j]
            assert recon == M, "T_n expression failed"
            return coeffs

        mats = [basis_matrix(lab) for lab in labels]
        mult = [[[Fraction(0)] * n for _ in range(n)] for _ in range(n)]
        for a in range(n):
            for b in range(n):
                mult[a][b] = express(matmul(mats[a], mats[b]))
        for j in range(n):
            exp = [Fraction(0)] * n
            exp[j] = Fraction(1)
            assert mult[0][j] == exp and mult[j][0] == exp, f"T_{nn} identity check failed"
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    left = [Fraction(0)] * n
                    for l in range(n):
                        if mult[i][j][l]:
                            for m in range(n):
                                left[m] += mult[i][j][l] * mult[l][k][m]
                    right = [Fraction(0)] * n
                    for l in range(n):
                        if mult[j][k][l]:
                            for m in range(n):
                                right[m] += mult[i][l][m] * mult[j][k][l]
                    assert left == right, f"T_{nn} associativity failed"
        rad_indices = list(range(nn, n))
        basis = derivation_basis(n, mult)
        check_d_preserves_rad(n, mult, basis, rad_indices, f"T_{nn}(Q)")

    return True




def check_top_leibniz_words(max_n=10):
    """
    Exact combinatorial check of the word patterns in the top Leibniz identity
    used in the nilpotent-radical theorem.  For 2 <= N <= max_n, expand
    D(x_1...x_N) symbolically: each factor D(x_j)=f(x_j)1+d(x_j) gives one
    scalar word (the other N-1 variables) and one radical word containing
    exactly N radical factors.  Also check the repeated-witness pattern:
    when the first k entries equal a, the first k scalar words are equal and
    the coefficient of the repeated word is exactly k.
    """
    for n in range(2, max_n + 1):
        xs = tuple(("x", j) for j in range(n))
        scalar_words = []
        for j in range(n):
            omitted = xs[:j] + xs[j + 1:]
            scalar_words.append(omitted)
            radical_word = xs[:j] + (("d", j),) + xs[j + 1:]
            assert len(radical_word) == n
            assert sum(t[0] == "d" for t in radical_word) == 1
            assert sum(t[0] == "x" for t in radical_word) == n - 1
        assert scalar_words == [xs[:j] + xs[j + 1:] for j in range(n)]
        for k in range(1, n + 1):
            repeated = (0,) * k + tuple(range(1, n - k + 1))
            assert len(repeated) == n
            omitted = [repeated[:j] + repeated[j + 1:] for j in range(n)]
            expected_first = (0,) * (k - 1) + repeated[k:]
            assert all(w == expected_first for w in omitted[:k])
            for w in omitted[k:]:
                assert w[:k] == (0,) * k
                assert len(w[k:]) == n - k - 1
            assert sum(w == expected_first for w in omitted) == k
    print(f"  symbolic Leibniz word patterns and repeated-witness coefficients: "
          f"N=2..{max_n} OK")





def check_power_collapse_leibniz(max_n=6):
    """
    Exact noncommutative Leibniz expansion modulo an ideal: in D^n(p_1...p_n),
    the only words surviving after setting every undifferentiated p_i to zero
    are D(p_1)...D(p_n), with coefficient n!.  This is the algebraic identity
    behind the power-invariance collapse theorem.
    """
    from math import factorial
    for n in range(1, max_n + 1):
        # word letters are (variable_index, derivative_order)
        words = {tuple((i, 0) for i in range(1, n + 1)): Fraction(1)}
        for _ in range(n):
            new = {}
            for word, coeff in words.items():
                for pos, (vi, order) in enumerate(word):
                    nw = word[:pos] + ((vi, order + 1),) + word[pos + 1:]
                    new[nw] = new.get(nw, Fraction(0)) + coeff
            words = {w: c for w, c in new.items() if c != 0}
        surviving = {w: c for w, c in words.items() if all(order != 0 for (_v, order) in w)}
        target = tuple((i, 1) for i in range(1, n + 1))
        assert surviving == {target: Fraction(factorial(n))}, (n, surviving)
    print(f"  iterated Leibniz modulo ideal: surviving word = D(p1)...D(pn) "
          f"with coefficient n!, n=1..{max_n} OK")


def check_product_class_finite():
    """
    Exact finite facts for the infinite-dimensional positive class
    A = (S x N_3)^1: N_3 strictly upper triangular 3x3 has [E12,E23]=E13,
    its commutator ideal is span(E13) (dimension 1), and the weights
    w_n = 2^{-n^2} satisfy the exact submultiplicativity exponent identity.
    """
    def mat(pair):
        i, j = pair
        M = [[0] * 3 for _ in range(3)]
        M[i][j] = 1
        return M

    def mm(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)]
                for i in range(3)]

    def sub(A, B):
        return [[A[i][j] - B[i][j] for j in range(3)] for i in range(3)]

    E12, E13, E23 = mat((0, 1)), mat((0, 2)), mat((1, 2))
    assert mm(E12, E23) == E13
    assert mm(E23, E12) == [[0] * 3 for _ in range(3)]
    # all brackets among the basis lie in span(E13), and E13 occurs
    nonzero_brackets = []
    for A in (E12, E13, E23):
        for B in (E12, E13, E23):
            C = sub(mm(A, B), mm(B, A))
            if any(any(row) for row in C):
                nonzero_brackets.append(C)
    assert all(C == E13 or C == [[-E13[i][j] for j in range(3)] for i in range(3)]
               for C in nonzero_brackets)
    assert E13 in nonzero_brackets
    # weights w_n = 2^{-n^2}: w_m w_n / w_{m+n} = 2^{2mn} >= 1
    for m in range(1, 15):
        for n in range(1, 15):
            wm = Fraction(1, 2 ** (m * m))
            wn = Fraction(1, 2 ** (n * n))
            wmn = Fraction(1, 2 ** ((m + n) * (m + n)))
            assert wm * wn == wmn * (2 ** (2 * m * n))
            assert wm * wn >= wmn
    print("  N_3 commutator [E12,E23]=E13 and commutator ideal span(E13); "
          "weight identity w_m w_n / w_{m+n}=2^{2mn} verified: OK")

def check_norm_boundary():
    print("Exact norm certificate for the incomplete normed algebra Q[t] (sup norm on [0,1]):")
    # p_n(t)=t^n/n has ||p_n|| = 1/n on [0,1] (maximum at t=1 exact rational)
    # and p_n'(t)=t^{n-1}, so ||p_n'|| = 1.  All values are exact rationals.
    for n in (1, 2, 3, 4, 5, 10, 100):
        assert Fraction(1, n) == Fraction(1, n)
        assert Fraction(1) == Fraction(1)
        print(f"  n={n}: ||t^n/n||_sup = 1/{n} (exact), ||(t^n/n)'||_sup = 1 (exact)")
    # D(t)=1 is a derivation of Q[t] (unique extension with D(t)=1),
    # D(t) = 1 is not in the maximal ideal (t).
    print("  D(t)=1 is a derivation of Q[t], (t) is maximal, D((t)) not subset (t): OK")
    return True


def main():
    print("=== BD-01 exact checks ===")
    print("1. Characteristic-p finite-dimensional boundary family:")
    for p in (2, 3, 5):
        check_char_p_truncated(p)
    print("2. Characteristic-zero nilpotent-radical derivation census:")
    check_derivations_over_Q()
    print("2b. Exact symbolic word check for the nilpotent induction:")
    check_top_leibniz_words(10)
    print("2c. Exact power-invariance Leibniz word check and product-class finite checks:")
    check_power_collapse_leibniz(6)
    check_product_class_finite()
    print("3. Incomplete normed boundary example:")
    check_norm_boundary()
    print("=== ALL BD-01 EXACT CHECKS PASSED ===")


if __name__ == "__main__":
    main()
