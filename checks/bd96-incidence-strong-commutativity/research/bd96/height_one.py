#!/usr/bin/env python3
"""Constructive BD-96 normalization for height-one incidence algebras.

The poset must have no three-element chain, so J^2=0 and every strict
relation is a cover.  The routine uses only exact arithmetic modulo A.p.
It implements the proof in results/bd96-incidence-strong-commutativity.md:
cut-supported diagonal shifts on bridges and a unit with diagonal entries 1.
"""


def bridge_data(n, edges):
    """Return (is_bridge, source_side_values) for every edge."""
    answer = []
    for removed, (x, y) in enumerate(edges):
        adj = [[] for _ in range(n)]
        for k, (u, v) in enumerate(edges):
            if k == removed:
                continue
            adj[u].append(v)
            adj[v].append(u)
        seen = {x}
        stack = [x]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        bridge = y not in seen
        values = [1 if z in seen else 0 for z in range(n)]
        answer.append((bridge, values))
    return answer


def source_equations_ok(A, alpha):
    """Check Proposition 2.4 (5)-(9) directly."""
    zero = (0,) * A.N
    # (5)
    for b in A.rad:
        for c in A.rad:
            if b != c and any(A.comm(alpha[b], A.basis[c])):
                return False
    # (6)
    for z in range(A.n):
        ez = A.diag[z]
        for b in A.rad:
            x, y = A.rel[b]
            if (z not in (x, y) or A.interval_length(x, y) > 1) \
                    and any(A.comm(alpha[ez], A.basis[b])):
                return False
    # (7)
    for b in A.rad:
        x, y = A.rel[b]
        if A.is_cover((x, y)):
            if A.comm(alpha[A.diag[x]], A.basis[b]) != \
                    A.comm(A.basis[b], alpha[A.diag[y]]):
                return False
    # (8), (9)
    return A.shift_is_bijective_strong(alpha)


def normalize_height_one(A, strict_edges, E):
    """Normalize an abelian n-space E containing the centre.

    Returns (alpha, unit, transformed_basis).  Raises ValueError with
    'bad non-bridge projection' for the exact obstruction in the report.
    The caller must supply a height-one poset and an abelian E for which the
    conclusion is claimed; all local proportionality and source equations
    are checked here.
    """
    p = A.p
    zero = (0,) * A.N
    assert len(E) == A.n
    assert len(strict_edges) == len(A.rad)
    # The strict edges and A.rad must have the same ordering.
    assert [A.rel[k] for k in A.rad] == list(strict_edges)
    bridges = bridge_data(A.n, strict_edges)
    alpha = [zero for _ in range(A.N)]
    mu = [0] * len(strict_edges)

    for k, (x, y) in enumerate(strict_edges):
        b = A.rad[k]
        projections = []
        for a in E:
            t = (a[A.diag[x]] - a[A.diag[y]]) % p
            u = a[b] % p
            projections.append((t, u))
        nonzero = [v for v in projections if v != (0, 0)]
        C = 0
        if nonzero:
            t0, u0 = nonzero[0]
            # Abelian E has at most a one-dimensional projection to this plane.
            for t, u in projections:
                if (t0 * u - t * u0) % p:
                    raise ValueError("non-abelian or two-dimensional local projection")
            if t0 % p:
                # C=0 and u-mu*t vanishes on the line.
                mu[k] = u0 * pow(t0, -1, p) % p
            else:
                # The line is radical.  Only a bridge supplies the shear C.
                if not bridges[k][0]:
                    raise ValueError("bad non-bridge projection")
                C = 1
                mu[k] = 1
                alpha[b] = A.diagonal(bridges[k][1])
    if not source_equations_ok(A, alpha):
        raise AssertionError("constructed shift failed source equations")

    unit = list(A.unit)
    for k, b in enumerate(A.rad):
        unit[b] = mu[k] % p
    unit = tuple(unit)
    images = A.inner_images(unit)
    transformed = []
    for a in E:
        shifted = A.apply_shift(alpha, a)
        transformed.append(A.apply_linear_images(images, shifted))
    for a in transformed:
        if any(a[b] % p for b in A.rad):
            raise AssertionError("constructed normalization left a radical coordinate")
    return alpha, unit, tuple(transformed)
