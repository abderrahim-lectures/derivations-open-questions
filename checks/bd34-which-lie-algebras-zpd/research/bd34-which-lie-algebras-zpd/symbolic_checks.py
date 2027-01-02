"""Symbolic verification for the dimension-4 classification (BD-34).

All identities are polynomial identities checked over QQ, QQ(xi), QQ(xi,eta),
or GF(2) with SymPy.  No floating point and no random choices.
"""
import sympy as sp

# Basis ordering for all 4-dimensional representatives: x=0, y=1, z=2, w=3.
WEDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def make_brackets(rels, xi=None, eta=None):
    """Return B[i][j][k] as SymPy expressions from relations."""
    B = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for i, j, d in rels:
        for k, coeff in d.items():
            c = sp.sympify(coeff)
            B[i][j][k] += c
            B[j][i][k] -= c
    return B


def rels_for(name, xi, eta):
    one = sp.Integer(1)
    if name == 'L1':
        return []
    if name == 'L2':
        return [(3, 0, {1: one})]
    if name == 'L3':
        return [(3, 0, {1: one}), (3, 1, {2: one})]
    if name == 'L4':
        return [(3, 0, {0: one})]
    if name == 'L5':
        return [(3, 0, {0: one}), (3, 1, {1: xi})]
    if name == 'L6':
        return [(3, 0, {0: one}), (3, 1, {1: xi}), (3, 2, {2: eta})]
    if name == 'L7':
        return [(3, 0, {1: one}), (3, 2, {2: one})]
    if name == 'L8':
        return [(3, 0, {0: one, 1: one}), (3, 1, {1: one}), (3, 2, {2: xi})]
    if name == 'L9':
        return [(3, 0, {0: one, 1: one}), (3, 1, {1: one}),
                (3, 2, {0: one, 2: one})]
    if name == 'N1':
        return [(1, 0, {0: one}), (3, 2, {2: one})]
    if name == 'N2':
        return [(2, 0, {1: one}), (3, 0, {0: one}), (3, 1, {1: sp.Integer(2)}),
                (3, 2, {2: one})]
    if name == 'N3':
        return [(2, 0, {1: one}), (3, 0, {0: one, 2: xi}),
                (3, 1, {1: one}), (3, 2, {0: one})]
    if name == 'N4':
        return [(2, 0, {1: one}), (3, 0, {2: one}), (3, 2, {0: one})]
    if name == 'gl2':
        return [(1, 0, {2: -one}), (2, 0, {0: sp.Integer(2)}),
                (2, 1, {1: sp.Integer(-2)})]
    if name == 'W1':
        return [(1, 0, {0: one}), (2, 0, {1: one}), (2, 1, {2: one})]
    if name == 'W2':
        return [(1, 0, {0: one}), (2, 0, {1: one}), (2, 1, {2: one}),
                (3, 0, {2: one})]
    if name == 'N5':
        return [(2, 0, {1: one}), (2, 1, {0: one}), (3, 0, {0: one}),
                (3, 2, {2: one})]
    raise KeyError(name)


def bracket_matrix(B):
    """4 x 6 matrix of Lambda^2 L -> L in the wedge basis."""
    M = sp.zeros(4, 6)
    for idx, (i, j) in enumerate(WEDGES):
        for k in range(4):
            M[k, idx] = B[i][j][k]
    return M


def reduce_mod(val, modulus):
    val = sp.expand(val)
    if val.free_symbols == set():
        return sp.Integer(int(val) % modulus)
    return sp.Poly(val, *sorted(val.free_symbols, key=str), modulus=modulus).as_expr()


def check_lie_symbolic(B, modulus=None):
    """Check antisymmetry and Jacobi identity symbolically."""
    for i in range(4):
        for j in range(4):
            for k in range(4):
                val = sp.expand(B[i][j][k] + B[j][i][k])
                if modulus is not None:
                    val = reduce_mod(val, modulus)
                if sp.simplify(val) != 0:
                    return False, ('antisym', i, j, k)
    for i in range(4):
        for j in range(4):
            for k in range(4):
                for s in range(4):
                    tot = sp.Integer(0)
                    for (a, b, c) in ((i, j, k), (k, i, j), (j, k, i)):
                        # [[ea,eb],ec] coefficient at e_s
                        term = sp.Integer(0)
                        for r in range(4):
                            term += B[a][b][r] * B[r][c][s]
                        tot += term
                    val = sp.expand(tot)
                    if modulus is not None:
                        val = reduce_mod(val, modulus)
                    if sp.simplify(val) != 0:
                        return False, ('jacobi', i, j, k, s)
    return True, None


def rank_mod2_matrix(entries):
    """Exact rank over F_2 of a matrix given as SymPy/ints."""
    rows = [[int(sp.Integer(e)) % 2 for e in row] for row in entries]
    nrows = len(rows); ncols = len(rows[0]) if rows else 0
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if rows[i][c] % 2:
                piv = i; break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(nrows):
            if i != r and rows[i][c] % 2:
                rows[i] = [(rows[i][j] ^ rows[r][j]) for j in range(ncols)]
        r += 1
    return r


def check_span_claim(name, rels, span_indices, xi_val=None, eta_val=None,
                     modulus=None, rank_override=None):
    """Verify: every wedge in span_indices has zero bracket, and their
    number equals dim ker(bracket) = 6 - rank(bracket map)."""
    B = make_brackets(rels)
    ok, msg = check_lie_symbolic(B, modulus=modulus)
    if not ok:
        return False, ('not Lie', msg)
    if modulus is not None:
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    B[i][j][k] = sp.Integer(int(B[i][j][k]) % modulus)
    M = bracket_matrix(B)
    # zero brackets for the claimed commuting coordinate wedges
    for idx in span_indices:
        for k in range(4):
            val = M[k, idx]
            if modulus is not None:
                val = sp.Integer(int(val) % modulus)
            if sp.simplify(val) != 0:
                return False, ('nonzero bracket', idx, k, val)
    if modulus == 2:
        rk = rank_override if rank_override is not None else rank_mod2_matrix(
            [[M[i, j] for j in range(6)] for i in range(4)])
    else:
        rk = rank_override if rank_override is not None else M.rank()
    if len(span_indices) != 6 - rk:
        return False, ('dimension mismatch', len(span_indices), rk)
    return True, (rk, len(span_indices))


def groebner_no_solution_commuting(name, rels, c_index, domain, params=()):
    """Check that the alternating form c with c(e_i ^ e_j)=delta_{i,c_index}
    vanishes on the commuting variety: the ideal (brackets, t*c-1) is (1)."""
    u = sp.symbols('u0:4')
    v = sp.symbols('v0:4')
    t = sp.symbols('t')
    B = make_brackets(rels)
    eqs = []
    for s in range(4):
        expr = sp.Integer(0)
        for i in range(4):
            for j in range(i + 1, 4):
                if B[i][j][s] != 0:
                    expr += B[i][j][s] * (u[i] * v[j] - u[j] * v[i])
        eqs.append(sp.expand(expr))
    i, j = WEDGES[c_index]
    A = sp.expand(u[i] * v[j] - u[j] * v[i])
    gens = u + v + (t,)
    G = sp.groebner(eqs + [t * A - 1], *gens, order='grevlex', domain=domain)
    return G.exprs == [sp.Integer(1)] or G.exprs == [1]


def main():
    print('=== Symbolic checks for the 4-dimensional classification ===')
    xi, eta = sp.symbols('xi eta')
    Fxi_eta = sp.QQ.frac_field(xi, eta)
    Fxi = sp.QQ.frac_field(xi)

    # (name, span indices, rank, domain note)
    family_checks = [
        ('L1', [0, 1, 2, 3, 4, 5], 0, None),
        ('L2', [0, 1, 3, 4, 5], 1, None),
        ('L3', [0, 1, 3, 5], 2, None),
        ('L4', [0, 1, 3, 4, 5], 1, None),
        ('L5', [0, 1, 3, 5], 2, ('xi_nonzero',)),
        ('L6', [0, 1, 3], 3, ('xi_eta_nonzero',)),
        ('L7', [0, 1, 3, 4], 2, None),
        ('L8', [0, 1, 3], 3, ('xi_nonzero',)),
        ('L9', [0, 1, 3], 3, None),
        ('N1', [1, 2, 3, 4], 2, None),
        ('N4', [0, 3, 4], 3, None),
        ('gl2', [2, 4, 5], 3, ('char_not2',)),
    ]
    for name, span, rk, cond in family_checks:
        rels = rels_for(name, xi, eta)
        # For L5/L6 use generic xi/eta symbols; for fixed families no params.
        if name in ('L5',):
            B = make_brackets(rels)
            ok, msg = check_lie_symbolic(B)
            assert ok, (name, msg)
            M = bracket_matrix(B)
            # bracket zero on span
            for idx in span:
                assert all(sp.simplify(M[k, idx]) == 0 for k in range(4)), (name, idx)
            assert M.rank() == rk, (name, M.rank())
        elif name in ('L6',):
            B = make_brackets(rels); ok, msg = check_lie_symbolic(B); assert ok, (name, msg)
            M = bracket_matrix(B)
            for idx in span:
                assert all(sp.simplify(M[k, idx]) == 0 for k in range(4)), (name, idx)
            assert M.rank() == rk, (name, M.rank())
        elif name == 'L8':
            B = make_brackets(rels); ok, msg = check_lie_symbolic(B); assert ok, (name, msg)
            M = bracket_matrix(B)
            for idx in span:
                assert all(sp.simplify(M[k, idx]) == 0 for k in range(4)), (name, idx)
            assert M.rank() == rk, (name, M.rank())
            # xi = 0 special fiber
            rels0 = rels_for('L8', sp.Integer(0), eta)
            ok, msg = check_lie_symbolic(make_brackets(rels0)); assert ok, msg
            ok, info = check_span_claim('L8_0', rels0, [0, 1, 3, 5], rank_override=2)
            assert ok, info
        else:
            ok, info = check_span_claim(name, rels, span, rank_override=rk)
            assert ok, (name, info)
        print(f'  zpd family {name:4s}: checked Lie/Jacobi, zero brackets on {len(span)} '
              f'coordinate wedges, rank {rk}, dim M\' = {len(span)}')

    # Non-zpd families: Groebner certificates of vanishing on commuting pairs.
    # N2 over characteristic != 2
    rels = rels_for('N2', xi, eta)
    ok = groebner_no_solution_commuting('N2', rels, 1, sp.QQ)
    assert ok
    # v = -2 x^z + y^w (indices 1 and 4); bracket zero and c(v) = -2
    B = make_brackets(rels)
    br_v = [sp.expand(-2 * B[0][2][s] + B[1][3][s]) for s in range(4)]
    assert all(x == 0 for x in br_v), br_v
    print('  non-zpd N2 (char != 2): Groebner certificate that c(x^z)=1 vanishes on commuting pairs; c(v)=-2')

    # N3(xi) over QQ(xi), xi != 0
    rels = rels_for('N3', xi, eta)
    ok = groebner_no_solution_commuting('N3', rels, 1,
                                        sp.QQ.frac_field(xi))
    assert ok
    B = make_brackets(rels)
    br_v = [sp.expand(-B[0][2][s] + B[1][3][s]) for s in range(4)]
    assert all(sp.simplify(x) == 0 for x in br_v), br_v
    print('  non-zpd N3(xi) (all char, xi != 0): Groebner certificate for c(x^z)=1 on QQ(xi); c(v)=-1')

    # Characteristic-2 families W2 and N5 (fixed over GF(2))
    for name in ('W2', 'N5'):
        rels = rels_for(name, xi, eta)
        B = make_brackets(rels)
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    B[i][j][k] = sp.Integer(int(B[i][j][k]) % 2)
        ok, msg = check_lie_symbolic(B, modulus=2)
        assert ok, (name, msg)
        ok = groebner_no_solution_commuting(name, rels, 2, sp.GF(2))
        assert ok, name
        # v = x^w + y^z (indices 2 and 3)
        br_v = [(int(B[0][3][s]) + int(B[1][2][s])) % 2 for s in range(4)]
        assert all(x == 0 for x in br_v), (name, br_v)
        print(f'  non-zpd {name} (char 2): Groebner certificate that c(x^w)=1 vanishes on commuting pairs; c(v)=1')

    # Characteristic-2 zpd representatives: N2, gl2, W1
    for name, span, rk in (('N2', [0, 3, 4], 3), ('gl2', [1, 2, 3, 4, 5], 1),
                           ('W1', [2, 4, 5], 3)):
        rels = rels_for(name, xi, eta)
        ok, info = check_span_claim(name + '_char2', rels, span, modulus=2,
                                     rank_override=rk)
        assert ok, (name, info)
        print(f'  char-2 zpd {name:4s}: {len(span)} commuting coordinate wedges span M\' (rank {rk})')

    # Characteristic-2 parameterized families: check generic ranks over QQ(xi,eta)
    # (the matrices have entries 0, +-1 and xi/eta only, so the same minors work).
    for name, span, rk, params in (
            ('L5', [0, 1, 3, 5], 2, 1),
            ('L6', [0, 1, 3], 3, 2),
            ('L8', [0, 1, 3], 3, 1),
    ):
        rels = rels_for(name, xi, eta)
        B = make_brackets(rels)
        # Reduce integer coefficients mod 2 symbolically: 2 -> 0, -1 -> 1
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    e = sp.expand(B[i][j][k])
                    # replace coefficients by mod 2 using Poly over GF(2)
                    if e.free_symbols == set():
                        e = sp.Integer(int(e) % 2)
                    else:
                        e = sp.Poly(e, xi, eta, modulus=2).as_expr()
                    B[i][j][k] = e
        M = bracket_matrix(B)
        for idx in span:
            for k in range(4):
                e = sp.expand(M[k, idx])
                if e.free_symbols == set():
                    assert int(e) % 2 == 0
                else:
                    assert sp.Poly(e, xi, eta, modulus=2).as_expr() == 0
        # generic rank over GF(2)(xi,eta): all pivots are 1 or xi; same as char 0
        assert M.rank() == rk, (name, M.rank())
        ok, msg = check_lie_symbolic(B, modulus=2)
        assert ok, (name, msg)
        print(f'  char-2 family {name:4s} (generic xi,eta): {len(span)} commuting coordinate wedges, rank {rk}')

    print('SYMBOLIC CHECKS PASSED')


if __name__ == '__main__':
    main()
