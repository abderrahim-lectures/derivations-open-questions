"""Pure-Python automorphism group enumerator for small graphs.

Uses joint color refinement on two copies of a graph with
individualization.  It replaces the external nauty programme `dreadnaut`
used by `all4_f2_full_graph_autos.py` to find the quotient graph's
automorphism group.  All arithmetic is exact.
"""
from collections import Counter, defaultdict


def adj_lists(qadj):
    m = len(qadj)
    return [[j for j in range(m) if qadj[i][j]] for i in range(m)]


def refine(colors_left, colors_right, nbrs):
    m = len(colors_left)
    while True:
        sigs = {}
        new_left = [0] * m
        new_right = [0] * m
        for v in range(m):
            sig = (colors_left[v], tuple(sorted(colors_left[u] for u in nbrs[v])))
            c = sigs.get(sig)
            if c is None:
                c = len(sigs)
                sigs[sig] = c
            new_left[v] = c
        for v in range(m):
            sig = (colors_right[v], tuple(sorted(colors_right[u] for u in nbrs[v])))
            c = sigs.get(sig)
            if c is None:
                c = len(sigs)
                sigs[sig] = c
            new_right[v] = c
        if Counter(new_left) != Counter(new_right):
            return None, None
        if new_left == colors_left and new_right == colors_right:
            return new_left, new_right
        colors_left, colors_right = new_left, new_right


def enum_autos(qadj, limit=None):
    m = len(qadj)
    nbrs = adj_lists(qadj)
    c_left, c_right = refine([0] * m, [0] * m, nbrs)
    if c_left is None:
        return []
    sols = []

    def rec(colors_left, colors_right):
        if limit is not None and len(sols) >= limit:
            return
        classes = defaultdict(list)
        for v, c in enumerate(colors_left):
            classes[c].append(v)
        target = None
        for c, verts in classes.items():
            if len(verts) > 1:
                if target is None or len(verts) < len(target[1]):
                    target = (c, verts)
        if target is None:
            rpos = {c: v for v, c in enumerate(colors_right)}
            sols.append(tuple(rpos[colors_left[v]] for v in range(m)))
            return
        c, lverts = target
        rverts = [v for v, cc in enumerate(colors_right) if cc == c]
        v0 = lverts[0]
        newc = max(max(colors_left), max(colors_right)) + 1 if m else 0
        for w in rverts:
            left = list(colors_left)
            right = list(colors_right)
            left[v0] = newc
            right[w] = newc
            nl, nr = refine(left, right, nbrs)
            if nl is not None:
                rec(nl, nr)

    rec(c_left, c_right)
    return sols
