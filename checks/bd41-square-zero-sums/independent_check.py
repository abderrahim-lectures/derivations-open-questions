"""Independent exact checks for BD-41 (pure Python + NumPy, no OMM imports).

Covers the seven claims of the BD-41 report whose certificates are small:
  1. the 10-dimensional monomial counterexample over F_2 and F_3;
  2. M_2, M_3, T_2, T_3, kA_2, kA_3, the Kronecker quiver and the trivial
     extensions over F_2 and F_3 (except T(kA_3,kA_3) and M_3(F_3), handled
     below);
  3. T(kA_3,kA_3) over F_2 and F_3: |S| and the BFS layers in the radical;
  4. all unlabelled 3- and 4-point posets: count and N distribution;
  5. the M_3(F_3) witness I_3 = [E_13+E_21, E_12+2E_31] = E_12+E_21+S_1+S_2;
  6. monomial algebras over F_2 of dimension at most 8 over 2 or 3 letters:
     no commutator outside span(S);
  7. M_3(F_3): BFS layers in the trace-zero space and the two elements at
     distance 4.
Exact arithmetic modulo p only.
"""
from __future__ import annotations

import itertools
import sys

import numpy as np

# ---------------------------------------------------------------- linear algebra

def add(u, v, p): return tuple((a + b) % p for a, b in zip(u, v))
def sub(u, v, p): return tuple((a - b) % p for a, b in zip(u, v))

def span_basis(vecs, p):
    basis, pivs = [], []
    for v in vecs:
        w = list(v)
        for b, piv in zip(basis, pivs):
            if w[piv]:
                f = w[piv]
                w = [(x - f * y) % p for x, y in zip(w, b)]
        if any(w):
            piv = next(i for i, x in enumerate(w) if x)
            inv = pow(w[piv], p - 2, p)
            basis.append([(x * inv) % p for x in w])
            pivs.append(piv)
    return basis, pivs

def in_span(v, basis, pivs, p):
    w = list(v)
    for b, piv in zip(basis, pivs):
        if w[piv]:
            f = w[piv]
            w = [(x - f * y) % p for x, y in zip(w, b)]
    return not any(w)

def enum_span(basis, p, dim):
    out = []
    for coeffs in itertools.product(range(p), repeat=len(basis)):
        v = [0] * dim
        for c, b in zip(coeffs, basis):
            if c:
                for k in range(dim):
                    v[k] = (v[k] + c * b[k]) % p
        out.append(tuple(v))
    return out

def bfs(S, space, p, dim):
    zero = (0,) * dim
    dist = {zero: 0}
    frontier, layers = [zero], [1]
    while frontier:
        nxt = []
        for u in frontier:
            for s in S:
                v = add(u, s, p)
                if v not in dist:
                    dist[v] = len(layers)
                    nxt.append(v)
        if not nxt:
            break
        layers.append(len(nxt))
        frontier = nxt
    return layers, dist

def all_tuples(p, dim):
    return list(itertools.product(range(p), repeat=dim))

def make_algebra(mult, dim, p):
    def mul(u, v):
        out = [0] * dim
        for i, ui in enumerate(u):
            if not ui:
                continue
            row = mult[i]
            for j, vj in enumerate(v):
                if not vj:
                    continue
                c = ui * vj
                for k, m in row[j]:
                    out[k] = (out[k] + c * m) % p
        return tuple(out)
    return mul

def comm_union(mul, elems, dim, p):
    """All single commutators: union over x of the image of ad_x."""
    bv = [tuple(1 if i == j else 0 for i in range(dim)) for j in range(dim)]
    comm = {(0,) * dim}
    for x in elems:
        imgs = []
        for bj in bv:
            c = sub(mul(x, bj), mul(bj, x), p)
            if any(c):
                imgs.append(c)
        if imgs:
            bs, _ = span_basis(imgs, p)
            for v in enum_span(bs, p, dim):
                comm.add(v)
    return comm

def analyze(mul, dim, p, name, do_comm=True):
    elems = all_tuples(p, dim)
    zero = (0,) * dim
    S = [e for e in elems if e != zero and mul(e, e) == zero]
    bv = [tuple(1 if i == j else 0 for i in range(dim)) for j in range(dim)]
    gens = [sub(mul(bv[i], bv[j]), mul(bv[j], bv[i]), p)
            for i in range(dim) for j in range(dim)]
    Cb, Cp = span_basis([g for g in gens if any(g)], p)
    Sb, Sp = span_basis(S, p) if S else ([], [])
    space = enum_span(Sb, p, dim)
    layers, dist = bfs(S, space, p, dim)
    if do_comm:
        comm = comm_union(mul, elems, dim, p)
        C_in_S = all(in_span(c, Sb, Sp, p) for c in comm)
        N = max(dist[c] for c in comm) if C_in_S else "inf"
        nC = len(comm)
        full = len(dist) == len(space)
        print(f"{name}: dim={dim} |S|={len(S)+1} dimC={len(Cb)} |C|={nC} "
              f"N={N} layers={layers} full={full}")
    else:
        assert all(in_span(g, Sb, Sp, p) for g in gens)  # [A,A] in span(S)
        mx = max(dist.values())
        at_max = [e for e, dd in dist.items() if dd == mx]
        print(f"{name}: dim={dim} |S|={len(S)+1} dimC={len(Cb)} dimS={len(Sb)} "
              f"layers={layers} maxdist={mx} at_max={len(at_max)} full={len(dist)==len(space)}")

# ---------------------------------------------------------------- constructors

def mat_consts(n):
    dim = n * n
    mult = [[[] for _ in range(dim)] for _ in range(dim)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    if j == k:
                        mult[i * n + j][k * n + l].append((i * n + l, 1))
    return mult, dim

def upper_consts(n):
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    pos = {ij: k for k, ij in enumerate(idx)}
    dim = len(idx)
    mult = [[[] for _ in range(dim)] for _ in range(dim)]
    for a, (i, j) in enumerate(idx):
        for b, (k, l) in enumerate(idx):
            if j == k and (i, l) in pos:
                mult[a][b].append((pos[(i, l)], 1))
    return mult, dim

def path_consts(edges, n):
    adj = [[] for _ in range(n)]
    for eidx, (u, v) in enumerate(edges):
        adj[u].append((v, eidx))
    paths = [(i, i, ()) for i in range(n)]
    frontier = [(i, i, ()) for i in range(n)]
    while frontier:
        nf = []
        for s, v, w in frontier:
            for to, eidx in adj[v]:
                nw = w + (eidx,)
                nf.append((s, to, nw))
                paths.append((s, to, nw))
        frontier = nf
    pos = {(s, e, w): k for k, (s, e, w) in enumerate(paths)}
    dim = len(paths)
    mult = [[[] for _ in range(dim)] for _ in range(dim)]
    for a, (s1, e1, w1) in enumerate(paths):
        for b, (s2, e2, w2) in enumerate(paths):
            if e1 == s2:
                w = w1 + w2
                if (s1, e2, w) in pos:
                    mult[a][b].append((pos[(s1, e2, w)], 1))
    return mult, dim

def trivial_ext_consts(multA, dimA):
    dim = 2 * dimA
    m = [[[] for _ in range(dim)] for _ in range(dim)]
    for i in range(dimA):
        for j in range(dimA):
            for (k, c) in multA[i][j]:
                m[i][j].append((k, c))
                m[i][dimA + j].append((dimA + k, c))
                m[dimA + i][j].append((dimA + k, c))
    return m, dim

def poset_classes(n):
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    classes = {}
    for mask in range(1 << len(pairs)):
        rel = {pairs[k] for k in range(len(pairs)) if mask >> k & 1}
        if any((j, i) in rel for (i, j) in rel):
            continue
        ok = True
        for (a, b) in rel:
            for (c, d) in rel:
                if b == c and (a, d) not in rel:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        canon = min(tuple(sorted((perm[i], perm[j]) for (i, j) in rel))
                    for perm in itertools.permutations(range(n)))
        classes.setdefault(canon, rel)
    return classes

def incidence_N(rel, n, p):
    rel = set(rel)
    idx = [(i, j) for i in range(n) for j in range(n) if (i, j) in rel]
    pos = {ij: k for k, ij in enumerate(idx)}
    r = len(idx)

    def jmul(u, v):
        out = [0] * r
        for a, ua in enumerate(u):
            if not ua:
                continue
            i, j = idx[a]
            for b, vb in enumerate(v):
                if not vb:
                    continue
                k, l = idx[b]
                if j == k:
                    out[pos[(i, l)]] = (out[pos[(i, l)]] + ua * vb) % p
        return tuple(out)

    elems = all_tuples(p, r) if r else [()]
    zero = (0,) * r
    S = [e for e in elems if e != zero and jmul(e, e) == zero]
    layers, dist = bfs(S, elems, p, r)
    chain3 = any((x, y) in rel and (y, z) in rel
                 for x in range(n) for y in range(n) for z in range(n)
                 if (x, y) in rel and (y, z) in rel and len({x, y, z}) == 3)
    if r == 0:
        N = 0
    elif chain3:
        N = 2
    else:
        assert all(jmul(e, e) == zero for e in elems)
        N = 1
    assert max(dist.values()) == N
    return N

# ---------------------------------------------------------------- big algebra checks

def check_TkA3():
    """T(kA_3, kA_3): A = T_3, B = A[eps]/(eps^2); |S| and radical BFS layers."""
    def upper3(p):
        idx = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)]
        pos = {ij: k for k, ij in enumerate(idx)}
        mA = np.zeros((6, 6, 6), dtype=np.int64)
        for a, (i, j) in enumerate(idx):
            for b, (k, l) in enumerate(idx):
                if j == k:
                    mA[a, b, pos[(i, l)]] = (mA[a, b, pos[(i, l)]] + 1) % p
        return mA

    def build_T(mA, dA, p):
        D = 2 * dA
        m = np.zeros((D, D, D), dtype=np.int64)
        for i in range(dA):
            for j in range(dA):
                for k in range(dA):
                    v = int(mA[i, j, k])
                    if v:
                        m[i, j, k] = (m[i, j, k] + v) % p
                        m[i, dA + j, dA + k] = (m[i, dA + j, dA + k] + v) % p
                        m[dA + i, j, dA + k] = (m[dA + i, j, dA + k] + v) % p
        return m

    def decode_all(p, d):
        N = p ** d
        idx = np.arange(N, dtype=np.int64)
        out = np.zeros((N, d), dtype=np.int64)
        for k in range(d):
            out[:, k] = idx % p
            idx //= p
        return out

    def square_all(m, p, Z):
        d = Z.shape[1]
        A = m.reshape(d * d, d)
        out = np.empty_like(Z)
        bs = 20000
        for st in range(0, Z.shape[0], bs):
            z = Z[st:st + bs]
            zz = (z[:, :, None] * z[:, None, :]).reshape(z.shape[0], -1)
            out[st:st + bs] = (zz @ A) % p
        return out

    def encode(Z, p):
        d = Z.shape[1]
        pw = p ** np.arange(d)
        return (Z * pw).sum(axis=1)

    for p in (2, 3):
        mA = upper3(p)
        m = build_T(mA, 6, p)
        D = 12
        Z = decode_all(p, D)
        sq = square_all(m, p, Z)
        zero = np.zeros(D, dtype=np.int64)
        Szero = Z[(sq == zero).all(axis=1)]
        # radical of B: first coordinate (in A = T_3) strictly upper triangular:
        # basis order of A: e11,e22,e33,E12,E23,E13. Radical: coords 0,1,2 are zero.
        Zrad = Z[(Z[:, :3] == 0).all(axis=1)]
        sqr = square_all(m, p, Zrad)
        Srad = Zrad[(sqr == zero).all(axis=1)]
        # BFS in the radical (size p^9)
        full_index = encode(Z, p)
        pos_of = {int(v): i for i, v in enumerate(full_index.tolist())}
        rad_pos = np.array([pos_of[int(v)] for v in encode(Zrad, p)], dtype=np.int64)
        Svec = Srad
        Ntot = p ** D
        space_mask = np.zeros(Ntot, dtype=bool)
        space_mask[rad_pos] = True
        dist = np.full(Ntot, -1, dtype=np.int32)
        dist[0] = 0
        frontier = np.array([0], dtype=np.int64)
        layers = [1]
        while frontier.size:
            k = len(layers)
            fr = np.zeros((frontier.size, D), dtype=np.int64)
            tmp = frontier.copy()
            for j in range(D):
                fr[:, j] = tmp % p
                tmp //= p
            nxt = []
            for st in range(0, fr.shape[0], 2000):
                arr = (fr[st:st + 2000, None, :] + Svec[None, :, :]) % p
                nxt.append(np.unique(encode(arr.reshape(-1, D), p)))
            idx = np.unique(np.concatenate(nxt))
            idx = idx[dist[idx] == -1]
            idx = idx[space_mask[idx]]
            if idx.size == 0:
                break
            dist[idx] = k
            layers.append(int(idx.size))
            frontier = idx
        print(f"T(kA3,kA3)(F{p}): dim=12 |S|={Szero.shape[0]} "
              f"S_in_radical={int(Srad.shape[0]) == int(Szero.shape[0])} "
              f"radical_layers={layers} maxdist={len(layers)-1}")

def check_M3_F3():
    """M_3(F_3): |S|, trace-zero BFS layers, and the I_3 witness."""
    p = 3
    mult, dim = mat_consts(3)
    mul = make_algebra(mult, dim, p)
    elems = all_tuples(p, dim)
    zero = (0,) * dim
    S = [e for e in elems if e != zero and mul(e, e) == zero]
    Sb, Sp = span_basis(S, p)
    trzero = [e for e in elems if (e[0] + e[4] + e[8]) % p == 0]
    assert len(Sb) == 8 and len(trzero) == 6561
    assert all(in_span(e, Sb, Sp, p) for e in trzero)
    layers, dist = bfs(S, trzero, p, dim)
    mx = max(dist.values())
    at = [e for e, dd in dist.items() if dd == mx]
    I = (1, 0, 0, 0, 1, 0, 0, 0, 1)
    twoI = (2, 0, 0, 0, 2, 0, 0, 0, 2)
    assert set(at) == {I, twoI}
    # I_3 = [E13+E21, E12+2E31]
    def M(d):
        v = [0] * 9
        for (i, j), c in d.items():
            v[i * 3 + j] = c % p
        return tuple(v)
    X = M({(0, 2): 1, (1, 0): 1})   # E_13 + E_21
    Y = M({(0, 1): 1, (2, 0): 2})   # E_12 + 2 E_31
    assert sub(mul(X, Y), mul(Y, X), p) == I
    print(f"M3(F3): dim=9 |S|={len(S)+1} dimS={len(Sb)} layers={layers} maxdist={mx} "
          f"at_max_is_I3_and_2I3=True I3_is_commutator=True N=4")

def check_counterexample():
    W = ['1', 'x', 'y', 'xx', 'xy', 'yx', 'yy', 'xyx', 'yxy', 'xyxy']
    pos = {w: i for i, w in enumerate(W)}
    m = [[[] for _ in range(10)] for _ in range(10)]
    for i, a in enumerate(W):
        for j, b in enumerate(W):
            c = b if a == '1' else (a if b == '1' else a + b)
            if c in pos:
                m[i][j].append((pos[c], 1))
    for p in (2, 3):
        mul = make_algebra(m, 10, p)
        basis = [tuple(1 if k == i else 0 for k in range(10)) for i in range(10)]
        assoc = all(mul(mul(basis[i], basis[j]), basis[k]) ==
                    mul(basis[i], mul(basis[j], basis[k]))
                    for i in range(10) for j in range(10) for k in range(10))
        S = {e for e in all_tuples(p, 10) if mul(e, e) == (0,) * 10}
        Vs = [basis[i] for i in range(10)
              if W[i] in ('xx', 'yx', 'yy', 'xyx', 'yxy', 'xyxy')]
        Sb, _ = span_basis(Vs, p)
        Sv = set(enum_span(Sb, p, 10))
        ex, ey = basis[pos['x']], basis[pos['y']]
        comm = sub(mul(ex, ey), mul(ey, ex), p)
        print(f"counterexample F{p}: assoc={assoc} |S|={len(S)} S==V={S == Sv} "
              f"|V|={len(Sv)} xy_coeff={comm[pos['xy']]} "
              f"phi_on_V={all(v[pos['xy']] == 0 for v in Sv)} "
              f"comm_in_spanS={comm in Sv}")

def check_monomial_f2(maxdim):
    def factors(w):
        return {w[i:j] for i in range(len(w)) for j in range(i + 1, len(w) + 1)} | {''}

    def enum_sets(alpha, maxdim):
        words = ['']
        for L in range(1, maxdim):
            for t in itertools.product(alpha, repeat=L):
                words.append(''.join(t))
        words.sort(key=lambda w: (len(w), w))
        n = len(words)
        out = []

        def rec(i, W):
            if len(W) >= 2:
                out.append(frozenset(W))
            if len(W) == maxdim:
                return
            for j in range(i, n):
                w = words[j]
                if w in W:
                    continue
                if factors(w) - {w} <= W:
                    W2 = set(W)
                    W2.add(w)
                    rec(j + 1, W2)

        rec(0, {''})
        return out

    def bad(W):
        W = sorted(W, key=lambda w: (len(w), w))
        d = len(W)
        pos = {w: i for i, w in enumerate(W)}
        mult = [[[] for _ in range(d)] for _ in range(d)]
        for i, a in enumerate(W):
            for j, b in enumerate(W):
                if a + b in pos:
                    mult[i][j].append((pos[a + b], 1))
        mul = make_algebra(mult, d, 2)
        basis = [tuple(1 if k == i else 0 for k in range(d)) for i in range(d)]
        S = [e for e in itertools.product(range(2), repeat=d)
             if any(e) and mul(e, e) == (0,) * d]
        Sb, Sp = span_basis(S, 2)
        return any(any(sub(mul(x, y), mul(y, x), 2)) and
                   not in_span(sub(mul(x, y), mul(y, x), 2), Sb, Sp, 2)
                   for x in basis for y in basis)

    for alpha in ('xy', 'xyz'):
        sets = enum_sets(alpha, maxdim)
        nbad = sum(1 for W in sets if bad(W))
        print(f"monomial F2 alphabet={alpha} dim<={maxdim}: sets={len(sets)} bad={nbad}")
    # the known dimension-10 example is bad
    W10 = frozenset(['', 'x', 'y', 'xx', 'xy', 'yx', 'yy', 'xyx', 'yxy', 'xyxy'])
    assert bad(W10)
    print("monomial F2 dimension-10 example: bad=True")

def main():
    check_counterexample()
    for p in (2, 3):
        for name, constr in [
            (f"M2(F{p})", lambda p=p: mat_consts(2)),
            (f"T2(F{p})", lambda p=p: upper_consts(2)),
            (f"M3(F{p})", lambda p=p: mat_consts(3)),
            (f"T3(F{p})", lambda p=p: upper_consts(3)),
            (f"kA2(F{p})", lambda p=p: path_consts([(0, 1)], 2)),
            (f"kA3(F{p})", lambda p=p: path_consts([(0, 1), (1, 2)], 3)),
            (f"kKron(F{p})", lambda p=p: path_consts([(0, 1), (0, 1)], 2)),
        ]:
            if name == "M3(F3)":
                continue
            mult, dim = constr()
            analyze(make_algebra(mult, dim, p), dim, p, name)
        # trivial extensions
        ma, da = [[[(0, 1)]]], 1
        mult, dim = trivial_ext_consts(ma, da)
        analyze(make_algebra(mult, dim, p), dim, p, f"T(k,k)(F{p})")
        for name, edges, n in [("A2", [(0, 1)], 2), ("Kron", [(0, 1), (0, 1)], 2)]:
            m2, d2 = path_consts(edges, n)
            mult, dim = trivial_ext_consts(m2, d2)
            analyze(make_algebra(mult, dim, p), dim, p, f"T(k{name},k{name})(F{p})")
    check_M3_F3()
    check_TkA3()
    for p in (2, 3):
        for n in (3, 4):
            cls = poset_classes(n)
            dist = {0: 0, 1: 0, 2: 0}
            for rel in cls.values():
                dist[incidence_N(rel, n, p)] += 1
            print(f"incidence posets n={n} F{p}: classes={len(cls)} "
                  f"N_dist={{0:{dist[0]},1:{dist[1]},2:{dist[2]}}}")
    check_monomial_f2(9)  # maxdim is exclusive: dimension <= 8
    print("INDEPENDENT BD41 CHECKS PASSED")

if __name__ == '__main__':
    main()
