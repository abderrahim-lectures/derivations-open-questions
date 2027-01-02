#!/usr/bin/env python3
"""Exact ranks for finite group algebras over F_p (p large).

For a finite group G we verify over F_p (p = 1009, p does not divide |G|):
  dim [C[G], C[G]] = |G| - (# conjugacy classes)
  dim [[C[G], C[G]], [C[G], C[G]]] = dim [C[G], C[G]].

The second rank is also an exact rank over Q: the subspace W=[C[G],C[G]]
has dimension at most |G|-#classes over Q, and rank_Q >= rank_{F_p}. Since
rank_{F_p} attains this upper bound, equality over Q follows. No floating
point is used.
"""
from itertools import permutations

P = 1009


def perm_mul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    out = [0] * len(p)
    for i, x in enumerate(p):
        out[x] = i
    return tuple(out)


def closure(gens, n):
    ident = tuple(range(n))
    seen = {ident}
    frontier = [ident]
    while frontier:
        nxt = []
        for g in frontier:
            for s in gens:
                h = perm_mul(g, s)
                if h not in seen:
                    seen.add(h)
                    nxt.append(h)
        frontier = nxt
    return sorted(seen)


def conj(h, g):
    return perm_mul(perm_mul(h, g), perm_inv(h))


def rank_mod(rows, ncols, p):
    """Gaussian elimination over F_p; rows are lists of ints."""
    rows = [[x % p for x in row] for row in rows if any(x % p for x in row)]
    r = 0
    nrows = len(rows)
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if rows[i][c]:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rr = rows[r]
                ri = rows[i]
                rows[i] = [(ri[j] - f * rr[j]) % p for j in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def basis_mod(vecs, ncols, p):
    """Return an RREF-ish basis of the span of vecs over F_p."""
    basis = []
    pivots = []
    for vec in vecs:
        w = [x % p for x in vec]
        for b, pv in zip(basis, pivots):
            if w[pv]:
                f = w[pv]
                w = [(w[j] - f * b[j]) % p for j in range(ncols)]
        pv = next((j for j, x in enumerate(w) if x), None)
        if pv is not None:
            inv = pow(w[pv], p - 2, p)
            w = [(x * inv) % p for x in w]
            basis.append(w)
            pivots.append(pv)
    return basis, pivots


def analyze(name, gens, n):
    G = closure(gens, n)
    N = len(G)
    idx = {g: i for i, g in enumerate(G)}
    # Conjugacy classes
    remaining = set(G)
    nclasses = 0
    while remaining:
        g = next(iter(remaining))
        cl = {conj(h, g) for h in G}
        remaining -= cl
        nclasses += 1
    # Generators of W=[C[G],C[G]]: group commutators delta_g delta_h - delta_h delta_g.
    gens_W = []
    for g in G:
        for h in G:
            gh = perm_mul(g, h)
            hg = perm_mul(h, g)
            if gh != hg:
                v = [0] * N
                v[idx[gh]] += 1
                v[idx[hg]] -= 1
                gens_W.append(v)
    W, _ = basis_mod(gens_W, N, P)
    dimW = len(W)
    expected = N - nclasses
    if dimW != expected:
        raise AssertionError(f"{name}: dim W={dimW} expected {expected}")

    def mul(u, v):
        out = [0] * N
        for i, ui in enumerate(u):
            if ui:
                gi = G[i]
                for j, vj in enumerate(v):
                    if vj:
                        out[idx[perm_mul(gi, G[j])]] = (out[idx[perm_mul(gi, G[j])]] + ui * vj) % P
        return out

    double_vecs = []
    for i in range(dimW):
        for j in range(i + 1, dimW):
            uv = mul(W[i], W[j])
            vu = mul(W[j], W[i])
            double_vecs.append([(uv[k] - vu[k]) % P for k in range(N)])
    dimD = rank_mod(double_vecs, N, P) if double_vecs else 0
    if dimD != dimW:
        raise AssertionError(f"{name}: dim [[W,W]]={dimD} != dimW={dimW}")
    print(f"  {name:5s} |G|={N:2d}, classes={nclasses}, "
          f"dim [A,A]={dimW:2d}, dim [[A,A],[A,A]]={dimD:2d} (mod {P}; exact over Q)")
    return name, N, nclasses, dimW, dimD


def main():
    print("BD-13 exact finite group-algebra commutator ranks (F_1009 certificate)")
    # Generators as permutations on {0,...,n-1}.
    s3 = [(1, 0, 2), (1, 2, 0)]
    s4 = [(1, 0, 2, 3), (1, 2, 3, 0)]
    a4 = [(1, 2, 0, 3), (1, 0, 3, 2)]
    a5 = [(1, 2, 3, 4, 0), (1, 2, 0, 3, 4)]  # (0 1 2 3 4) and (0 1 2); generate A5
    for name, gens, n in [("S3", s3, 3), ("S4", s4, 4), ("A4", a4, 4), ("A5", a5, 5)]:
        analyze(name, gens, n)
    print("ALL FINITE GROUP-ALGEBRA RANK CHECKS PASSED")


if __name__ == "__main__":
    main()
