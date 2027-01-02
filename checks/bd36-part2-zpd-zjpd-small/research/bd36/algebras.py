"""Constructors of exact finite-dimensional algebras over F_p."""
from zpd_core import Algebra

def table_from_structure(p, n, products):
    """products: dict (i,j)-> list of coeffs length n, missing = 0."""
    mult = [[[0]*n for _ in range(n)] for _ in range(n)]
    for (i,j), v in products.items():
        mult[i][j] = [x % p for x in v]
    return mult

def matrix_algebra(n, p, name=None):
    N = n*n
    mult = [[[0]*N for _ in range(N)] for _ in range(N)]
    def idx(i,j): return i*n+j
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    if j == k:
                        mult[idx(i,j)][idx(k,l)][idx(i,l)] = 1 % p
    return Algebra(p, mult, name or f"M_{n}(F_{p})")

def upper_triangular(n, p, name=None):
    pairs = [(i,j) for i in range(n) for j in range(i,n)]
    d = len(pairs); pos = {ij:k for k,ij in enumerate(pairs)}
    mult = [[[0]*d for _ in range(d)] for _ in range(d)]
    for a,(i,j) in enumerate(pairs):
        for b,(k,l) in enumerate(pairs):
            if j == k:
                mult[a][b][pos[(i,l)]] = 1 % p
    return Algebra(p, mult, name or f"T_{n}(F_{p})")

def strictly_upper(n, p, name=None):
    pairs = [(i,j) for i in range(n) for j in range(i+1,n)]
    d = len(pairs)
    if d == 0:
        return Algebra(p, [], name or f"N_{n}(F_{p})")
    pos = {ij:k for k,ij in enumerate(pairs)}
    mult = [[[0]*d for _ in range(d)] for _ in range(d)]
    for a,(i,j) in enumerate(pairs):
        for b,(k,l) in enumerate(pairs):
            if j == k:
                mult[a][b][pos[(i,l)]] = 1 % p
    return Algebra(p, mult, name or f"N_{n}(F_{p})")

def incidence_algebra(le_pairs, p, name=None):
    """le_pairs: list of (x,y) meaning x <= y (reflexive poset relation). Basis e_{xy}."""
    pairs = list(le_pairs); d = len(pairs); pos = {ij:k for k,ij in enumerate(pairs)}
    mult = [[[0]*d for _ in range(d)] for _ in range(d)]
    for a,(x,y) in enumerate(pairs):
        for b,(u,v) in enumerate(pairs):
            if y == u:
                mult[a][b][pos[(x,v)]] = 1 % p
    return Algebra(p, mult, name or f"I(P,F_{p})")

def poset_pairs(elements, lt):
    """lt: list of strict cover/order pairs (a,b), a<b. Returns reflexive closure incl (x,x)."""
    elems = list(elements)
    # transitive closure via Floyd
    rel = set(lt)
    for x in elems: rel.add((x,x))
    changed = True
    while changed:
        changed = False
        for (a,b) in list(rel):
            for (c,d) in list(rel):
                if b == c and (a,d) not in rel:
                    rel.add((a,d)); changed = True
    return sorted(rel, key=lambda t: (t[0],t[1]))

def path_algebra(vertices, arrows, relations=None, p=3, name=None):
    """Acyclic quiver path algebra. vertices: list; arrows: list (src,dst,label)."""
    vertices=list(vertices); arrows=list(arrows)
    arrows_from = {}
    for (s,t,a) in arrows:
        arrows_from.setdefault(s, []).append((t,a))
    # path represented as (source, label1, label2, ...); identity at v is (v,)
    def dfs(start, cur, seq):
        out = [(start,)+tuple(seq)]
        for (t,a) in arrows_from.get(cur, []):
            out += dfs(start, t, seq+[a])
        return out
    paths = []
    for v in vertices:
        paths += dfs(v, v, [])
    paths = sorted(set(paths))
    d = len(paths); pos = {pa:i for i,pa in enumerate(paths)}
    # end vertex: map (cur,label)->dst
    arrow_dst = {}
    for (s,t,a) in arrows:
        arrow_dst.setdefault((s,a), t)
    def end(pa):
        v = pa[0]
        for lab in pa[1:]:
            v = arrow_dst[(v,lab)]
        return v
    mult = [[[0]*d for _ in range(d)] for _ in range(d)]
    for i,pa in enumerate(paths):
        ea = end(pa)
        for j,pb in enumerate(paths):
            if pb[0] == ea:
                pc = pa + pb[1:]
                if pc in pos:
                    mult[i][j][pos[pc]] = 1 % p
    if relations:
        raise NotImplementedError
    return Algebra(p, mult, name or "kQ")

def trivial_extension(A, left_actions, right_actions, name=None):
    """T(A,M): basis A (n) then M (m). left_actions[a][j] = coords in M of a.m_j;
    right_actions[a][j] = coords of m_j.a. dim n+m."""
    p=A.p; n=A.n; m=len(left_actions[0])
    d=n+m
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    for i in range(n):
        for j in range(n):
            for k in range(n): mult[i][j][k]=A.mult[i][j][k]
    for a in range(n):
        for j in range(m):
            for k in range(m):
                mult[a][n+j][n+k] = left_actions[a][j][k] % p
                mult[n+j][a][n+k] = right_actions[a][j][k] % p
    # M*M = 0
    return Algebra(p, mult, name or f"T({A.name},M)")

def direct_sum(A,B,name=None):
    p=A.p; n=A.n; m=B.n; d=n+m
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    for i in range(n):
        for j in range(n):
            for k in range(n): mult[i][j][k]=A.mult[i][j][k]
    for i in range(m):
        for j in range(m):
            for k in range(m): mult[n+i][n+j][n+k]=B.mult[i][j][k]
    return Algebra(p,mult,name or f"{A.name} x {B.name}")

def op_algebra(A,name=None):
    return Algebra(A.p, [[A.mult[j][i] for j in range(A.n)] for i in range(A.n)], name or (A.name+"^op"))

def base_change_table(p, mult_int):
    """mult_int with integer structure constants reduced mod p."""
    n=len(mult_int)
    return Algebra(p, [[[x % p for x in v] for v in row] for row in mult_int], f"table_mod_{p}")

def zero_algebra(n,p,name=None):
    return Algebra(p, [[[0]*n for _ in range(n)] for _ in range(n)], name or f"Zero_{n}")

def group_algebra_cyclic(m,p,name=None):
    # F_p[C_m] basis g^0..g^{m-1}
    mult=[[[0]*m for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            mult[i][j][(i+j)%m] = 1 % p
    return Algebra(p,mult,name or f"F_{p}[C_{m}]")
