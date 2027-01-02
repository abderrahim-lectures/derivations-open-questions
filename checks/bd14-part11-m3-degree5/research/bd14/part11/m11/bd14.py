#!/usr/bin/env python3
"""Exact local utilities for the BD-14 size-39 c=1/c=2 audit."""
from __future__ import annotations

import itertools
import json
import math
from collections import defaultdict, deque
from pathlib import Path

from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

HERE = Path(__file__).resolve().parent
PERMS = list(itertools.permutations(range(5)))
WORDS = ["".join(map(str, p)) for p in PERMS]
WORD_INDEX = {w: i for i, w in enumerate(WORDS)}
N = 120
FULL = (1 << N) - 1


def load_adjacency(path: Path = HERE / "inputs" / "adjacency46.txt"):
    rows = [[int(x) for x in line.split()] for line in path.read_text().splitlines()]
    assert len(rows) == N and all(len(r) == N for r in rows)
    adj = [sum((1 << j) for j, x in enumerate(row) if x) for row in rows]
    assert all(a.bit_count() == 46 for a in adj)
    assert all(((adj[i] >> j) & 1) == ((adj[j] >> i) & 1) for i in range(N) for j in range(N))
    return adj


ADJ = load_adjacency()
SIG = [[0] * N for _ in range(5)]
FIBRE = [[0] * N for _ in range(5)]
for j in range(5):
    sigs = sorted({tuple(v for v in p if v != j) for p in PERMS})
    mp = {s: k for k, s in enumerate(sigs)}
    assert len(sigs) == 24
    for i, p in enumerate(PERMS):
        SIG[j][i] = mp[tuple(v for v in p if v != j)]
    for i in range(N):
        for k in range(N):
            if SIG[j][i] == SIG[j][k]:
                FIBRE[j][i] |= 1 << k
ACT = [[0] * N for _ in range(N)]
for gi, g in enumerate(PERMS):
    for i, p in enumerate(PERMS):
        ACT[gi][i] = WORD_INDEX["".join(str(g[x]) for x in p)]


def verts(m):
    out = []
    while m:
        b = m & -m
        out.append(b.bit_length() - 1)
        m ^= b
    return out


def mask_of(vs):
    out = 0
    for v in vs:
        out |= 1 << v
    return out


def transform_mask(m, gi):
    out = 0
    for v in verts(m):
        out |= 1 << ACT[gi][v]
    return out


def connected(m):
    if not m:
        return False
    reached = m & -m
    frontier = reached
    while frontier:
        near = 0
        f = frontier
        while f:
            b = f & -f
            near |= ADJ[b.bit_length() - 1]
            f ^= b
        frontier = near & m & ~reached
        reached |= frontier
    return reached == m


def external(cm):
    near = 0
    for v in verts(cm):
        near |= ADJ[v]
    return (near & ~cm & FULL).bit_count()


def closure(core, J):
    cur = core
    rounds = []
    while True:
        rem = 0
        for v in verts(cur):
            if any((FIBRE[j][v] & cur).bit_count() == 1 for j in J):
                rem |= 1 << v
        if not rem:
            return cur, rounds
        rounds.append(rem.bit_count())
        cur &= ~rem


def comp_data(C):
    cm = mask_of(C)
    assert connected(cm)
    ext = external(cm)
    near = 0
    for v in C:
        near |= ADJ[v]
    U = FULL & ~(cm | near)
    J = [j for j in range(5) if any((FIBRE[j][v] & cm).bit_count() == 1 for v in C)]
    core, rounds = closure(U, J)
    return ext, U, J, core, rounds


def no_singleton(T, J):
    return not any((FIBRE[j][v] & T).bit_count() == 1 for j in J for v in verts(T))


def canonical_orbit(C):
    images = {tuple(sorted(ACT[gi][v] for v in C)) for gi in range(N)}
    return min(images), images


def eval_word_unit(word, mats):
    cur = "I"
    for ch in word:
        x = mats[int(ch)]
        if cur == "I":
            cur = x
        elif cur is None or x is None:
            return None
        else:
            r, c = divmod(cur, 3)
            s, t = divmod(x, 3)
            if c != s:
                return None
            cur = r * 3 + t
    return cur


def verify_cross(rec, C, T):
    C = set(C)
    T = set(T)
    assert rec["word_u"] in C and rec["word_v"] in T
    assert [k for k in range(5) if rec["u"][k] != rec["v"][k]] == [rec["j"]]
    for w in C | T:
        eu = eval_word_unit(WORDS[w], rec["u"])
        ev = eval_word_unit(WORDS[w], rec["v"])
        if w == rec["word_u"]:
            assert eu == rec["E"] and ev is None, (w, eu, ev)
        elif w == rec["word_v"]:
            assert ev == rec["E"] and eu is None, (w, eu, ev)
        else:
            assert eu is None and ev is None, ("extra nonzero", w, eu, ev, rec)


def orient_cross_record(rec, cw, tw, C, T):
    for u, v in ((rec["u"], rec["v"]), (rec["v"], rec["u"])):
        r = dict(j=rec["j"], E=rec["E"], word_u=cw, word_v=tw, u=u, v=v)
        try:
            verify_cross(r, C, T)
            return r
        except AssertionError:
            pass
    raise AssertionError(("cannot orient record", rec, cw, tw))


def unit_matrix(idx):
    M = [[0] * 3 for _ in range(3)]
    r, c = divmod(idx, 3)
    M[r][c] = 1
    return M


def matmul_int(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def identity3():
    return [[1, 0, 0], [0, 1, 0], [0, 0, 1]]


def eval_word_int(word, mats):
    out = identity3()
    for ch in word:
        out = matmul_int(out, mats[int(ch)])
    return out


def mat_scalar(M, V):
    if all(v == 0 for row in M for v in row):
        return 0
    for i in range(3):
        for j in range(3):
            if V[i][j] != 0:
                if M[i][j] % V[i][j]:
                    return None
                s = M[i][j] // V[i][j]
                if all(M[a][b] == s * V[a][b] for a in range(3) for b in range(3)):
                    return s
                return None
    return None


def verify_line(rec, support_words):
    u, v, j, Eidx = rec["u"], rec["v"], rec["j"], rec["E"]
    assert [k for k in range(5) if u[k] != v[k]] == [j]
    mu = [unit_matrix(x) for x in u]
    mv = [unit_matrix(x) for x in v]
    E = unit_matrix(Eidx)
    anchor = "01234"
    W0 = mat_scalar(eval_word_int(anchor, mu), E)
    W1 = mat_scalar(eval_word_int(anchor, mv), E)
    assert W0 in (0, 1) and W1 in (0, 1) and (W0 or W1)
    d = {}
    for w in support_words:
        if w == anchor:
            continue
        hu = mat_scalar(eval_word_int(w, mu), E)
        hv = mat_scalar(eval_word_int(w, mv), E)
        assert hu in (0, 1) and hv in (0, 1)
        c = hu * W1 - hv * W0
        if c:
            d[w] = c
    assert len(d) == 1 and next(iter(d.values())) in (1, -1), d
    return d


Q0 = [j for j in range(N) if j != 0 and not ((ADJ[0] >> j) & 1)]
Q0mask = mask_of(Q0)
CORE0, CORE0_ROUNDS = closure(Q0mask, range(5))
CORE0_SET = set(verts(CORE0))
Q0_SET = set(Q0)
CPOS = {v: i + 1 for i, v in enumerate(verts(CORE0))}
QPOS = {v: len(CORE0_SET) + j + 1 for j, v in enumerate(Q0)}


def sat_component_bound(s):
    """SAT iff a proper partner-closed component obeys the c=1 size bounds."""
    maxm = s - 2
    K = 74 - s
    clauses = [[CPOS[v] for v in verts(CORE0)]]
    for j in range(5):
        groups = defaultdict(list)
        for v in verts(CORE0):
            groups[SIG[j][v]].append(v)
        for v in verts(CORE0):
            sibs = [u for u in groups[SIG[j][v]] if u != v]
            clauses.append(([-CPOS[v]] + [CPOS[u] for u in sibs]) if sibs else [-CPOS[v]])
    top = len(CORE0_SET) + len(Q0)
    cnf = CardEnc.atmost(lits=[CPOS[v] for v in verts(CORE0)], bound=maxm,
                         top_id=top, encoding=EncType.seqcounter)
    clauses += cnf.clauses
    top = max(top, cnf.nv)
    for w in Q0:
        zw = QPOS[w]
        if w in CORE0_SET:
            clauses.append([-CPOS[w], -zw])
            for d in verts(CORE0):
                if d != w and ((ADJ[w] >> d) & 1):
                    clauses.append([-CPOS[d], CPOS[w], zw])
        else:
            for d in verts(CORE0):
                if (ADJ[w] >> d) & 1:
                    clauses.append([-CPOS[d], zw])
    cnf2 = CardEnc.atmost(lits=[QPOS[w] for w in Q0], bound=K,
                          top_id=top, encoding=EncType.seqcounter)
    clauses += cnf2.clauses
    with Solver(name="cadical153", bootstrap_with=clauses) as sol:
        return sol.solve()


def sat_disconnected_no_isolated(U, Tsz):
    """SAT iff some Tsz-subset of U splits into two sides of size >=2.

    X and Y partition the selected subset and all cross edges are forbidden.
    UNSAT therefore proves that every Tsz-subset is connected or has an
    isolated vertex.  This is an exact Boolean certificate, not a flow bound.
    """
    U = list(U)
    m = len(U)
    x = list(range(1, m + 1))
    y = list(range(m + 1, 2 * m + 1))
    clauses = [[-x[i], -y[i]] for i in range(m)]
    for i, u in enumerate(U):
        for j in range(i + 1, m):
            if (ADJ[u] >> U[j]) & 1:
                clauses.append([-x[i], -y[j]])
                clauses.append([-x[j], -y[i]])
    top = 2 * m
    for lits, bound, kind in ((x + y, Tsz, "equals"), (x, 2, "atleast"),
                              (y, 2, "atleast")):
        cnf = getattr(CardEnc, kind)(lits=lits, bound=bound, top_id=top,
                                    encoding=EncType.seqcounter)
        clauses += cnf.clauses
        top = max(top, cnf.nv)
    with Solver(name="cadical153", bootstrap_with=clauses) as sol:
        return sol.solve()


def partner_closed_models(core, J, Tsz, forbidden=()):
    """Enumerate all T subset core of size Tsz with no singleton J-fibre."""
    vs = verts(core)
    pos = {v: i + 1 for i, v in enumerate(vs)}
    clauses = []
    for v in vs:
        for j in J:
            sibs = [u for u in verts(FIBRE[j][v] & core) if u != v]
            clauses.append([-pos[v]] + [pos[u] for u in sibs])
    for v in forbidden:
        assert v in pos
        clauses.append([-pos[v]])
    cnf = CardEnc.equals(lits=[pos[v] for v in vs], bound=Tsz, top_id=len(vs),
                         encoding=EncType.seqcounter)
    clauses += cnf.clauses
    out = []
    with Solver(name="cadical153", bootstrap_with=clauses) as sol:
        while sol.solve():
            model = set(sol.get_model())
            T = tuple(v for v in vs if pos[v] in model)
            out.append(T)
            # With fixed cardinality, blocking the selected set blocks exactly
            # this model and no other subset of the same size.
            sol.add_clause([-pos[v] for v in T])
    return out


def verify_line_unit(rec, support_words, anchor="01234"):
    """Fast exact matrix-unit version of the common-line bridge check."""
    u, v, j, Eidx = rec["u"], rec["v"], rec["j"], rec["E"]
    assert [k for k in range(5) if u[k] != v[k]] == [j]
    assert anchor in support_words
    au = eval_word_unit(anchor, u)
    av = eval_word_unit(anchor, v)
    assert (au is not None) ^ (av is not None)
    if au is not None:
        assert au == Eidx
    if av is not None:
        assert av == Eidx
    W0 = int(au is not None)
    W1 = int(av is not None)
    d = {}
    for w in support_words:
        if w == anchor:
            continue
        eu = eval_word_unit(w, u)
        ev = eval_word_unit(w, v)
        for val in (eu, ev):
            if val is not None:
                assert val == Eidx
        c = int(eu is not None) * W1 - int(ev is not None) * W0
        if c:
            d[w] = c
    assert len(d) == 1 and next(iter(d.values())) in (1, -1), d
    return d


def transport_line_record(rec, gi):
    """Transport a line record by the left-S5 action PERMS[gi]."""
    g = PERMS[gi]
    ug = [None] * 5
    vg = [None] * 5
    for k in range(5):
        ug[g[k]] = rec["u"][k]
        vg[g[k]] = rec["v"][k]
    return dict(u=ug, v=vg, j=g[rec["j"]], E=rec["E"])


def verify_c2_line(rec, C, T):
    """Verify a common-E two-slice record and its monomial ratio determinant.

    If H0/H1 are the support coefficient sums on the two slices, the flex
    combination (xi,eta)=(H1,-H0) gives f=0 and g=(lambda_T-lambda_C)D E,
    where D=sum_{c,t}(h1_c*h0_t-h0_c*h1_t) alpha_c alpha_t.
    """
    C = tuple(C)
    T = tuple(T)
    support = list(C) + list(T)
    assert rec["word_c"] in C and rec["word_t"] in T
    assert [k for k in range(5) if rec["u"][k] != rec["v"][k]] == [rec["j"]]
    h0 = {}
    h1 = {}
    nonzero_values = set()
    for w in support:
        eu = eval_word_unit(WORDS[w], rec["u"])
        ev = eval_word_unit(WORDS[w], rec["v"])
        h0[w] = int(eu is not None)
        h1[w] = int(ev is not None)
        if eu is not None:
            nonzero_values.add(eu)
        if ev is not None:
            nonzero_values.add(ev)
    assert nonzero_values == {rec["E"]}, (nonzero_values, rec["E"])
    d = {}
    for c in C:
        for t in T:
            coeff = h1[c] * h0[t] - h0[c] * h1[t]
            if coeff:
                d[(c, t)] = coeff
    assert d == {(rec["word_c"], rec["word_t"]): rec["d"]}, (d, rec)
    assert rec["d"] in (-1, 1)
    return d


def graph_components(mask):
    """Connected components of an induced G46 subgraph as bit masks."""
    left = mask
    out = []
    while left:
        seed = left & -left
        comp = seed
        frontier = seed
        left ^= seed
        while frontier:
            near = 0
            f = frontier
            while f:
                bit = f & -f
                near |= ADJ[bit.bit_length() - 1]
                f ^= bit
            frontier = near & left
            left &= ~frontier
            comp |= frontier
        out.append(comp)
    return out


def singleton_linkage_certificate(C, T):
    """Exact component graph linked by shared singleton contraction fibres."""
    S = mask_of(C) | T
    comps = graph_components(S)
    component_of = {v: i for i, comp in enumerate(comps) for v in verts(comp)}
    labels = [set() for _ in comps]
    for j in range(5):
        groups = defaultdict(list)
        for v in verts(S):
            groups[SIG[j][v]].append(v)
        for vs in groups.values():
            if len(vs) == 1:
                labels[component_of[vs[0]]].add(j)
    start = component_of[C[0]]
    seen = {start}
    stack = [start]
    while stack:
        i = stack.pop()
        for k in range(len(comps)):
            if k not in seen and labels[i] & labels[k]:
                seen.add(k)
                stack.append(k)
    return dict(connected=len(seen) == len(comps),
                component_sizes=[c.bit_count() for c in comps],
                labels=[sorted(x) for x in labels],
                reached=sorted(seen))


def disconnected_no_isolated_models(U, Tsz):
    """Return (SAT, all models) for a disconnected subset with sides >=2.

    q_i records selection, while x_i/y_i give a two-side partition with no
    cross edges.  If SAT, models are enumerated exhaustively by blocking each
    selected q-set; fixed cardinality makes that block exact and nonredundant.
    """
    U = list(U)
    m = len(U)
    x = list(range(1, m + 1))
    y = list(range(m + 1, 2 * m + 1))
    q = list(range(2 * m + 1, 3 * m + 1))
    clauses = []
    for i in range(m):
        clauses += [[-x[i], -y[i]], [-q[i], x[i], y[i]],
                    [-x[i], q[i]], [-y[i], q[i]]]
    for i, u in enumerate(U):
        for j in range(i + 1, m):
            if (ADJ[u] >> U[j]) & 1:
                clauses += [[-x[i], -y[j]], [-x[j], -y[i]]]
    top = 3 * m
    for lits, bound, kind in ((q, Tsz, "equals"), (x, 2, "atleast"),
                              (y, 2, "atleast")):
        cnf = getattr(CardEnc, kind)(lits=lits, bound=bound, top_id=top,
                                    encoding=EncType.seqcounter)
        clauses += cnf.clauses
        top = max(top, cnf.nv)
    models = []
    with Solver(name="cadical153", bootstrap_with=clauses) as sol:
        if not sol.solve():
            return False, []
        while True:
            model = set(sol.get_model())
            selected = [i for i in range(m) if q[i] in model]
            models.append(tuple(U[i] for i in selected))
            sol.add_clause([-q[i] for i in selected])
            if not sol.solve():
                break
    return True, models
