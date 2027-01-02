#!/usr/bin/env python3
"""Exact rational checks for the BD-50 c0/quiver counterexample.

No floating point, randomness, or numerical approximation is used. Paths are
increasing tuples of vertices; singleton tuples are trivial paths.
"""
from fractions import Fraction
from itertools import combinations


def paths(n):
    return [p for r in range(1, n + 1)
            for p in combinations(range(1, n + 1), r)]


def arrows(n):
    return [(i, j) for i in range(1, n + 1) for j in range(i + 1, n + 1)]


def clean(a):
    return {p: c for p, c in a.items() if c}


def add(a, b):
    out = dict(a)
    for p, c in b.items():
        out[p] = out.get(p, Fraction(0)) + c
    return clean(out)


def scale(a, lam):
    return clean({p: lam * c for p, c in a.items()})


def sub(a, b):
    return add(a, scale(b, Fraction(-1)))


def path_mul(p, q):
    return p + q[1:] if p[-1] == q[0] else None


def mul(a, b):
    out = {}
    for p, c in a.items():
        for q, d in b.items():
            r = path_mul(p, q)
            if r is not None:
                out[r] = out.get(r, Fraction(0)) + c * d
    return clean(out)


def commutator(a, b):
    return sub(mul(a, b), mul(b, a))


def unit(n):
    return {(i,): Fraction(1) for i in range(1, n + 1)}


def norm1(a):
    return sum((abs(c) for c in a.values()), Fraction(0))


def opnorm(a, basis):
    """Exact norm of left multiplication on the l1-normed algebra.

    The l1 unit ball is the convex hull of phased basis vectors, so the
    operator norm is the largest l1 norm of a*q over basis paths q.
    """
    return max((norm1(mul(a, {q: Fraction(1)})) for q in basis),
               default=Fraction(0))


def ceil_log2(n):
    assert n >= 1
    return (n - 1).bit_length()


def highest_bit_color(p):
    diff = (p[0] - 1) ^ (p[-1] - 1)
    assert diff > 0
    return diff.bit_length() - 1


def arrow_sum(n):
    return {p: Fraction(1) for p in arrows(n)}


def dy_data(n):
    d = {(i,): Fraction(i) for i in range(1, n + 1)}
    y = {(i, j): Fraction(1, i - j) for i, j in arrows(n)}
    return d, y


def shift_graph(n):
    verts = arrows(n)
    index = {v: i for i, v in enumerate(verts)}
    adj = [set() for _ in verts]
    for i, j in verts:
        for k in range(j + 1, n + 1):
            u, v = index[(i, j)], index[(j, k)]
            adj[u].add(v)
            adj[v].add(u)
    return verts, [sorted(a) for a in adj]


def colorable_k(verts, adj, k):
    """Deterministic DSATUR backtracking; return a coloring or None."""
    m = len(verts)
    colors = [-1] * m
    neighbor_colors = [set() for _ in range(m)]

    def visit(done):
        if done == m:
            return True
        best, best_key = None, None
        for v in range(m):
            if colors[v] >= 0:
                continue
            key = (len(neighbor_colors[v]), len(adj[v]), -v)
            if best_key is None or key > best_key:
                best, best_key = v, key
        for color in range(k):
            if color in neighbor_colors[best]:
                continue
            colors[best] = color
            changed = []
            for w in adj[best]:
                if colors[w] < 0 and color not in neighbor_colors[w]:
                    neighbor_colors[w].add(color)
                    changed.append(w)
            if visit(done + 1):
                return True
            for w in changed:
                neighbor_colors[w].remove(color)
            colors[best] = -1
        return False

    return colors if visit(0) else None


def shift_chromatic_number(n):
    verts, adj = shift_graph(n)
    for k in range(1, ceil_log2(n) + 1):
        coloring = colorable_k(verts, adj, k)
        if coloring is not None:
            return k, coloring
    raise AssertionError("upper bound coloring failed")


def check_algebra(n):
    basis = paths(n)
    basis_set = set(basis)
    one = unit(n)
    singleton = {p: {p: Fraction(1)} for p in basis}

    # Basis closure, associativity, and unit identities.
    for p in basis:
        for q in basis:
            r = path_mul(p, q)
            assert r is None or r in basis_set
            assert mul(singleton[p], singleton[q]) == (
                {} if r is None else {r: Fraction(1)})
    if n <= 5:
        for p in basis:
            for q in basis:
                for r in basis:
                    left = mul(mul(singleton[p], singleton[q]), singleton[r])
                    right = mul(singleton[p], mul(singleton[q], singleton[r]))
                    assert left == right, (n, p, q, r)
    for p in basis:
        assert mul(one, singleton[p]) == singleton[p]
        assert mul(singleton[p], one) == singleton[p]

    # Every positive-length path is the difference of two idempotents.
    for p in basis:
        if len(p) == 1:
            continue
        e = {(p[0],): Fraction(1)}
        ep = add(e, singleton[p])
        assert mul(ep, ep) == ep, (n, p)
        assert sub(ep, e) == singleton[p]

    # Explicit commutator and exact square-zero upper-bound decomposition.
    d, y = dy_data(n)
    c = arrow_sum(n)
    assert commutator(d, y) == c, n
    k = ceil_log2(n)
    color_classes = [{} for _ in range(k)]
    for p in basis:
        if len(p) > 1:
            b = highest_bit_color(p)
            assert 0 <= b < k
            color_classes[b][p] = Fraction(1)
    for b, elements in enumerate(color_classes):
        for p in elements:
            for q in elements:
                assert path_mul(p, q) is None, (n, b, p, q)
        assert mul(elements, elements) == {}
    reconstructed = {}
    for p in arrows(n):
        reconstructed = add(reconstructed,
                            {p: color_classes[highest_bit_color(p)][p]})
    assert reconstructed == c

    # Operator norm renorming: ||1||=1 and equivalence inequalities.
    assert norm1(one) == n
    assert opnorm(one, basis) == 1
    test_elements = [d, y, c, one] + [singleton[p] for p in basis]
    for a in test_elements:
        oa = opnorm(a, basis)
        assert oa <= norm1(a)
        assert norm1(a) <= n * oa
    if n <= 5:
        for p in basis:
            for q in basis:
                a, b = singleton[p], singleton[q]
                assert (opnorm(mul(a, b), basis)
                        <= opnorm(a, basis) * opnorm(b, basis))

    # Rational scalings making the global x and y sequences c0.
    alpha = Fraction(1, n * (1 + norm1(d)))
    beta = Fraction(1, n * (1 + norm1(y)))
    assert alpha > 0 and beta > 0
    assert opnorm(scale(d, alpha), basis) < Fraction(1, n)
    assert opnorm(scale(y, beta), basis) < Fraction(1, n)
    scaled_c = scale(c, alpha * beta)
    assert commutator(scale(d, alpha), scale(y, beta)) == scaled_c
    assert (opnorm(scaled_c, basis)
            <= opnorm(scale(d, alpha), basis)
            * opnorm(scale(y, beta), basis))
    return {"n": n, "dimension": len(basis), "k": k,
            "norm1_D": norm1(d), "norm1_Y": norm1(y),
            "alpha": alpha, "beta": beta,
            "opnorm_scaled_D": opnorm(scale(d, alpha), basis),
            "opnorm_scaled_Y": opnorm(scale(y, beta), basis),
            "opnorm_scaled_c": opnorm(scaled_c, basis)}


def main():
    print("BD-50 exact counterexample checks")
    print("Arithmetic: Fraction and integer only; deterministic; no randomness.")
    for n in range(1, 9):
        row = check_algebra(n)
        print("n={n} dim={dimension} k=ceil(log2(n))={k} "
              "||D||1={norm1_D} ||Y||1={norm1_Y}".format(**row))
        print("  alpha={alpha} beta={beta}".format(**row))
        print("  opnorm(alpha D)={opnorm_scaled_D} "
              "opnorm(beta Y)={opnorm_scaled_Y} "
              "opnorm(scaled commutator)={opnorm_scaled_c}".format(**row))

    print("Shift-graph chromatic numbers (deterministic exhaustive backtracking):")
    for n in range(2, 8):
        chi, coloring = shift_chromatic_number(n)
        assert chi == ceil_log2(n)
        verts, adj = shift_graph(n)
        for v, neighbors in enumerate(adj):
            for w in neighbors:
                assert coloring[v] != coloring[w]
        print("  n=%d: chi=%d, ceil(log2(n))=%d, vertices=%d"
              % (n, chi, ceil_log2(n), len(verts)))

    for global_k in range(0, 6):
        n = 2
        while ceil_log2(n) <= global_k:
            n += 1
        assert ceil_log2(n) > global_k
        print("  global sum with k=%d summands fails at component n=%d "
              "(component length %d)" % (global_k, n, ceil_log2(n)))
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
