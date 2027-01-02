#!/usr/bin/env python3
"""Exact BD-65 checks for retracts and acyclic Leavitt path algebras.

All arithmetic is over F_2 and uses the exact bitmask linear algebra in
``strong_degree.py`` (copied from the project's BD-06 work).  There is no
floating point and no randomness.

For a finite acyclic graph, the Leavitt path algebra has matrix units
alpha beta^* indexed by paths alpha,beta ending at the same sink.  The
constructor below uses precisely those units and the multiplication

    (alpha beta^*)(gamma delta^*) = delta_{beta,gamma} alpha delta^*.

The ordinary path algebra is constructed independently by concatenation.
"""
from strong_degree import AlgF2, direct_product_f2, ops_f2, strong_degree_f2


def path_end(path, edges):
    start, word = path
    return start if not word else edges[word[-1]][1]


def all_paths(n, edges):
    """All paths, including one length-zero path at each vertex."""
    paths = [(v, ()) for v in range(n)]

    def extend(path):
        if len(path[1]) > n:
            raise ValueError("the graph is not acyclic")
        for k, (source, _target) in enumerate(edges):
            if source == path_end(path, edges):
                new = (path[0], path[1] + (k,))
                paths.append(new)
                extend(new)

    for v in range(n):
        extend((v, ()))
    return paths


def check_identity_and_associativity(A):
    basis = A.basis()
    for b in basis:
        assert A.mul(A.one, b) == b, "left identity fails"
        assert A.mul(b, A.one) == b, "right identity fails"
    for a in basis:
        for b in basis:
            ab = A.mul(a, b)
            for c in basis:
                assert A.mul(ab, c) == A.mul(a, A.mul(b, c)), "associativity fails"


def leavitt_acyclic_f2(n, edges):
    """Construct L_{F_2}(E) from its sink matrix units."""
    paths = all_paths(n, edges)
    sinks = [v for v in range(n) if all(source != v for source, _ in edges)]
    assert sinks, "a finite nonempty acyclic graph must have a sink"
    at_sink = {w: [p for p in paths if path_end(p, edges) == w] for w in sinks}

    keys = []
    index = {}
    for w in sinks:
        pw = at_sink[w]
        for i in range(len(pw)):
            for j in range(len(pw)):
                index[(w, i, j)] = len(keys)
                keys.append((w, i, j))
    d = len(keys)
    mult = [[0] * d for _ in range(d)]
    for a, (w, i, j) in enumerate(keys):
        for b, (v, k, ell) in enumerate(keys):
            if w == v and j == k:
                mult[a][b] = 1 << index[(w, i, ell)]
    unit_mask = 0
    for w in sinks:
        for i in range(len(at_sink[w])):
            unit_mask |= 1 << index[(w, i, i)]
    A = AlgF2(d, mult, unit_mask=unit_mask)
    info = {
        "sinks": sinks,
        "path_counts": {w: len(at_sink[w]) for w in sinks},
        "paths": paths,
    }
    return A, info


def ordinary_path_algebra_f2(n, edges):
    """Construct the ordinary path algebra by path concatenation."""
    paths = all_paths(n, edges)
    index = {p: i for i, p in enumerate(paths)}
    d = len(paths)
    mult = [[0] * d for _ in range(d)]
    for i, p in enumerate(paths):
        for j, q in enumerate(paths):
            if path_end(p, edges) == q[0]:
                pq = (p[0], p[1] + q[1])
                mult[i][j] = 1 << index[pq]
    unit_mask = sum(1 << index[(v, ())] for v in range(n))
    return AlgF2(d, mult, unit_mask=unit_mask), len(paths)


def histogram(A, ops=None):
    if ops is None:
        ops = ops_f2(A)
    hist = {}
    for t in range(1 << A.d):
        degree = strong_degree_f2(A, t, ops)
        hist[degree] = hist.get(degree, 0) + 1
    return dict(sorted(hist.items()))


def check_graph(name, n, edges, expected_degree, expected_hist=None):
    L, info = leavitt_acyclic_f2(n, edges)
    check_identity_and_associativity(L)
    assert L.d == sum(count * count for count in info["path_counts"].values())
    h = histogram(L)
    assert max(h) == expected_degree, (name, h, expected_degree)
    if expected_degree == 1:
        assert h == {1: 1 << L.d}, (name, h)
    if expected_hist is not None:
        assert h == expected_hist, (name, h, expected_hist)
    print(
        f"LPA {name}: dim={L.d}, sink path counts={info['path_counts']}, "
        f"elements={1 << L.d}, histogram={h}, max={max(h)}"
    )

    P, path_count = ordinary_path_algebra_f2(n, edges)
    check_identity_and_associativity(P)
    assert P.d == path_count == len(info["paths"])
    hp = histogram(P)
    assert hp == {1: 1 << P.d}, (name, "ordinary path algebra", hp)
    print(
        f"ordinary path algebra {name}: dim={P.d}, elements={1 << P.d}, "
        f"histogram={hp}, max=1"
    )


def check_retract_counterexample():
    """Exhaustively check the product formula and a strict retract inequality."""
    B, _ = leavitt_acyclic_f2(2, [(0, 1)])
    A = direct_product_f2(B, B)
    check_identity_and_associativity(A)
    ops_a = ops_f2(A)
    ops_b = ops_f2(B)
    db = [strong_degree_f2(B, b, ops_b) for b in range(1 << B.d)]
    da = [strong_degree_f2(A, a, ops_a) for a in range(1 << A.d)]

    for a in range(1 << A.d):
        lo = a & ((1 << B.d) - 1)
        hi = a >> B.d
        assert da[a] == min(db[lo], db[hi]), (a, da[a], db[lo], db[hi])
        assert da[a] <= db[lo], ("projection monotonicity", a)
    for b in range(1 << B.d):
        diagonal = b | (b << B.d)
        assert db[b] <= da[diagonal], ("section monotonicity", b)
        assert da[diagonal] == db[b], ("diagonal product formula", b)

    # Basis vector 1 is a noncentral nilpotent matrix unit in B.  In A=B x B,
    # a=(b,0) has degree min(2,1)=1, while its first projection b has degree 2.
    b = 1 << 1
    a = b
    assert db[b] == 2 and da[a] == 1, (db[b], da[a])
    assert max(db) == max(da) == 2
    print(
        "retract A=M_2(F_2) x M_2(F_2) -> B=M_2(F_2): "
        "all 256 product formulas and all projection/section inequalities passed; "
        f"strict elementwise example s-deg_A({a})={da[a]}, "
        f"s-deg_B(projection)={db[b]}, ring maxima=2"
    )


def main():
    print("=== BD-65 exact retract and acyclic-LPA checks over F_2 ===")
    m2_hist = {1: 2, 2: 14}
    m3_hist = {1: 2, 2: 98, 3: 412}
    check_graph("isolated vertex", 1, [], 1, {1: 2})
    check_graph("one edge", 2, [(0, 1)], 2, m2_hist)
    check_graph("two-edge line", 3, [(0, 1), (1, 2)], 3, m3_hist)
    check_graph("two parallel edges", 2, [(0, 1), (0, 1)], 3, m3_hist)
    check_graph("two sinks", 3, [(0, 1), (0, 2)], 2)
    check_graph("M_2 block plus isolated K block", 3, [(0, 1)], 1, {1: 32})
    check_retract_counterexample()
    print("ALL BD-65 EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
