#!/usr/bin/env python3
"""Exact zpd calculations for finite-dimensional Lie algebras over prime fields.

No floating point and no randomness are used.  For a prime field F_p, the
function `exhaustive_zpd` enumerates every ordered pair (x,y) in L x L and
therefore computes span K'_L exactly.  It also emits linear-algebra
certificates for both possible answers.

The wedge basis is e_i wedge e_j, i<j.  A non-zpd certificate consists of:
  * c, the values of an alternating form on that wedge basis;
  * m, a coordinate vector in M'_L = ker(Lambda^2 L -> L);
  * an exhaustive verification that c(x wedge y)=0 whenever [x,y]=0;
  * the exact identities B*m=0 and c*m != 0, where B is the bracket matrix.
A zpd certificate expresses every vector in a basis of M'_L as an exact
linear combination of enumerated commuting wedges.
"""
from itertools import product


def inv(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError
    return pow(a, p - 2, p)


def rref(rows, ncols, p):
    """Reduced row echelon form over F_p; return (nonzero rows, pivots)."""
    a = [[x % p for x in row] for row in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        pivot = next((i for i in range(r, len(a)) if a[i][c] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        scale = inv(a[r][c], p)
        a[r] = [(scale * x) % p for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c] % p:
                scale = a[i][c]
                a[i] = [(a[i][j] - scale * a[r][j]) % p
                        for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == len(a):
            break
    return a[:r], pivots


def rank(rows, ncols, p):
    return len(rref(rows, ncols, p)[1])


def nullspace(rows, ncols, p):
    """A standard basis of {x : sum_j rows[i][j]x[j]=0 for all i}."""
    a, pivots = rref(rows, ncols, p)
    pivot_set = set(pivots)
    result = []
    for free in range(ncols):
        if free in pivot_set:
            continue
        v = [0] * ncols
        v[free] = 1
        for i, pivot in enumerate(pivots):
            v[pivot] = (-a[i][free]) % p
        result.append(v)
    return result


def mat_vec(matrix, vector, p):
    return [sum(a * b for a, b in zip(row, vector)) % p for row in matrix]


def dot(a, b, p):
    return sum(x * y for x, y in zip(a, b)) % p


def solve_linear(rows, rhs, ncols, p):
    """Return one exact solution of rows*x=rhs, or None."""
    a = [[x % p for x in row] + [b % p] for row, b in zip(rows, rhs)]
    pivots = []
    r = 0
    for c in range(ncols):
        pivot = next((i for i in range(r, len(a)) if a[i][c]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        scale = inv(a[r][c], p)
        a[r] = [(scale * x) % p for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c]:
                scale = a[i][c]
                a[i] = [(a[i][j] - scale * a[r][j]) % p
                        for j in range(ncols + 1)]
        pivots.append(c)
        r += 1
        if r == len(a):
            break
    for row in a[r:]:
        if all(x == 0 for x in row[:ncols]) and row[ncols] != 0:
            return None
    x = [0] * ncols
    for i, c in enumerate(pivots):
        x[c] = a[i][ncols]
    assert mat_vec(rows, x, p) == [b % p for b in rhs]
    return x


class LieAlgebra:
    """Structure constants over F_p in a basis e_0,...,e_(n-1)."""
    def __init__(self, n, upper, p, name="L"):
        self.n = n
        self.p = p
        self.name = name
        self.brackets = [[[0] * n for _ in range(n)] for _ in range(n)]
        for (i, j), value in upper.items():
            assert 0 <= i < j < n and len(value) == n
            self.brackets[i][j] = [x % p for x in value]
            self.brackets[j][i] = [-x % p for x in value]
        self.wedges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        self.m = len(self.wedges)
        self.bracket_matrix = [[self.brackets[i][j][k] for (i, j) in self.wedges]
                               for k in range(n)]
        self.m_basis = nullspace(self.bracket_matrix, self.m, p)

    def check_lie(self):
        """Exhaustively check alternatingness and the Jacobi identity."""
        n, p = self.n, self.p
        for i in range(n):
            if any(self.brackets[i][i]):
                return False, ("not alternating", i)
            for j in range(n):
                if any((self.brackets[i][j][k] + self.brackets[j][i][k]) % p
                       for k in range(n)):
                    return False, ("not skew", i, j)
        for i, j, k in product(range(n), repeat=3):
            value = [0] * n
            for a, b, c in ((i, j, k), (k, i, j), (j, k, i)):
                for r in range(n):
                    coefficient = self.brackets[a][b][r]
                    for s in range(n):
                        value[s] = (value[s] + coefficient *
                                    self.brackets[r][c][s]) % p
            if any(value):
                return False, ("Jacobi", i, j, k, value)
        return True, None

    def bracket(self, x, y):
        n, p = self.n, self.p
        out = [0] * n
        for i in range(n):
            if x[i] == 0:
                continue
            for j in range(n):
                if y[j] == 0:
                    continue
                coefficient = x[i] * y[j] % p
                if coefficient:
                    for k in range(n):
                        out[k] = (out[k] + coefficient *
                                  self.brackets[i][j][k]) % p
        return out

    def wedge(self, x, y):
        p = self.p
        return [(x[i] * y[j] - x[j] * y[i]) % p for i, j in self.wedges]

    def vectors(self):
        return product(range(self.p), repeat=self.n)

    def exhaustive_commuting_wedges(self):
        """Return all ordered commuting pairs and their wedge vectors."""
        vectors = list(self.vectors())
        pairs = []
        rows = []
        for x in vectors:
            for y in vectors:
                if not any(self.bracket(x, y)):
                    pairs.append((x, y))
                    rows.append(self.wedge(x, y))
        return pairs, rows

    def exhaustive_zpd(self, certificate_limit=8):
        """Decide zpd over F_p by exhaustive enumeration of all pairs."""
        pairs, rows = self.exhaustive_commuting_wedges()
        reduced, pivots = rref(rows, self.m, self.p)
        dim_s = len(pivots)
        dim_m = len(self.m_basis)
        assert dim_s <= dim_m, "span K' is not contained in M'; check input"
        result = {
            "name": self.name, "p": self.p, "n": self.n,
            "dim_M": dim_m, "dim_span_K": dim_s,
            "commuting_ordered_pairs": len(pairs), "zpd": dim_s == dim_m,
        }
        if dim_s == dim_m:
            expressions = []
            for target in self.m_basis[:certificate_limit]:
                design = [[rows[i][j] for i in range(len(rows))]
                          for j in range(self.m)]
                coefficients = solve_linear(design, target, len(rows), self.p)
                assert coefficients is not None
                used = [(i, coefficient) for i, coefficient in enumerate(coefficients)
                        if coefficient]
                expressions.append({"target": target, "terms": [
                    {"coefficient": coefficient, "x": pairs[i][0], "y": pairs[i][1],
                     "wedge": rows[i]} for i, coefficient in used]})
            result["zpd_certificate"] = expressions
            result["zpd_certificate_truncated"] = len(self.m_basis) > certificate_limit
            return result

        annihilator = nullspace(reduced, self.m, self.p)
        certificate = None
        for c in annihilator:
            for m in self.m_basis:
                value = dot(c, m, self.p)
                if value:
                    certificate = (c, m, value)
                    break
            if certificate:
                break
        assert certificate is not None
        c, m, value = certificate
        assert not any(mat_vec(self.bracket_matrix, m, self.p))
        for x, y in pairs:
            assert dot(c, self.wedge(x, y), self.p) == 0
        result["non_zpd_certificate"] = {
            "alternating_form_on_wedge_basis": c,
            "wedge_basis": self.wedges,
            "m_in_M_prime": m,
            "bracket_matrix_times_m": mat_vec(self.bracket_matrix, m, self.p),
            "c_dot_m": value,
            "vanishing_checked_on_ordered_pairs": len(pairs),
        }
        return result


def two_step_algebra(v_dim, w_dim, forms, p, name="L"):
    """L=V+W, V and W abelian, [V,V] given by alternating forms into W."""
    n = v_dim + w_dim
    upper = {}
    for i in range(v_dim):
        for j in range(i + 1, v_dim):
            upper[i, j] = [0] * v_dim + [forms[k][i][j] % p
                                          for k in range(w_dim)]
    return LieAlgebra(n, upper, p, name)


def two_step_reduction_data(v_dim, forms, p):
    """Exact data for B:Lambda^2 V->W in the two-step reduction."""
    wedges = [(i, j) for i in range(v_dim) for j in range(i + 1, v_dim)]
    w_dim = len(forms)
    bmatrix = [[forms[k][i][j] % p for i, j in wedges] for k in range(w_dim)]
    kernel = nullspace(bmatrix, len(wedges), p)
    vectors = list(product(range(p), repeat=v_dim))

    def bracket(u, v):
        return [sum(forms[k][i][j] * (u[i] * v[j] - u[j] * v[i])
                    for i, j in wedges) % p for k in range(w_dim)]

    pairs, rows = [], []
    for u in vectors:
        for v in vectors:
            if not any(bracket(u, v)):
                pairs.append((u, v))
                rows.append([(u[i] * v[j] - u[j] * v[i]) % p for i, j in wedges])
    return bmatrix, kernel, pairs, rows, wedges


def exhaustive_two_step_census(v_dim, w_dim, p):
    """Exhaust all alternating B:Lambda^2 F_p^v_dim -> F_p^w_dim."""
    wedges = [(i, j) for i in range(v_dim) for j in range(i + 1, v_dim)]
    form_size = len(wedges)
    total = p ** (w_dim * form_size)
    counts = {"zpd": 0, "non_zpd": 0}
    examples = []
    for code in range(total):
        digits = []
        value = code
        for _ in range(w_dim * form_size):
            digits.append(value % p)
            value //= p
        forms = []
        at = 0
        for k in range(w_dim):
            matrix = [[0] * v_dim for _ in range(v_dim)]
            for i, j in wedges:
                matrix[i][j] = digits[at]
                matrix[j][i] = -digits[at] % p
                at += 1
            forms.append(matrix)
        bmatrix, kernel, pairs, rows, wedge_basis = two_step_reduction_data(
            v_dim, forms, p)
        dim_s = rank(rows, len(wedges), p)
        dim_m = len(kernel)
        assert dim_s <= dim_m
        key = "zpd" if dim_s == dim_m else "non_zpd"
        counts[key] += 1
        if key == "non_zpd" and len(examples) < 8:
            reduced, _ = rref(rows, len(wedges), p)
            annihilator = nullspace(reduced, len(wedges), p)
            witness = None
            for c in annihilator:
                for m in kernel:
                    if dot(c, m, p):
                        witness = (c, m, dot(c, m, p))
                        break
                if witness:
                    break
            assert witness is not None
            c, m, value = witness
            for u, v in pairs:
                wedge = [(u[i] * v[j] - u[j] * v[i]) % p for i, j in wedges]
                assert dot(c, wedge, p) == 0
            examples.append({
                "code": code, "forms_upper": [
                    [forms[k][i][j] for i, j in wedges] for k in range(w_dim)],
                "dim_M": dim_m, "dim_span_K": dim_s,
                "certificate": {"c": c, "m": m, "c_dot_m": value,
                                "wedge_basis": wedge_basis,
                                "commuting_pairs_checked": len(pairs)},
            })
    return {"v_dim": v_dim, "w_dim": w_dim, "p": p, "total": total,
            "counts": counts, "non_zpd_examples": examples}


if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    census = sub.add_parser("two-step-census")
    census.add_argument("v_dim", type=int)
    census.add_argument("w_dim", type=int)
    census.add_argument("p", type=int)
    args = parser.parse_args()
    if args.command == "two-step-census":
        print(json.dumps(exhaustive_two_step_census(
            args.v_dim, args.w_dim, args.p), indent=2))
