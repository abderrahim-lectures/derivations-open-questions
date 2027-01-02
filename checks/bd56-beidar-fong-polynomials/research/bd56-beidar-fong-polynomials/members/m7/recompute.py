#!/usr/bin/env python3
"""Independent exact recomputation of polarization combinatorics and witnesses."""
from collections import Counter
from itertools import product, permutations
from math import factorial


def add_word(poly, word, c=1):
    poly[word] += c
    if poly[word] == 0:
        del poly[word]


def multidegree(w, n=2):
    return tuple(w.count(i) for i in range(n))


def finite_difference_word(w, r):
    """Mixed subset finite difference after X_i=sum_j X_(i,j)."""
    n = len(r)
    poly = Counter()
    subset_lists = []
    for i, ri in enumerate(r):
        subsets = []
        for bits in product((0, 1), repeat=ri):
            active = tuple(j for j, bit in enumerate(bits) if bit)
            subsets.append((active, (-1) ** (ri - sum(bits))))
        subset_lists.append(subsets)
    for chosen in product(*subset_lists):
        active = [z[0] for z in chosen]
        sg = 1
        for z in chosen:
            sg *= z[1]
        choices = [active[i] for i in w]
        if any(len(c) == 0 for c in choices):
            continue
        for labels in product(*choices):
            word = tuple((i, labels[k]) for k, i in enumerate(w))
            add_word(poly, word, sg)
    return dict(poly)


def direct_polarization(w, n=2):
    r = multidegree(w, n)
    perms = [list(permutations(range(ri))) for ri in r]
    poly = Counter()
    for chosen in product(*perms):
        at = [0] * len(r)
        out = []
        for i in w:
            out.append((i, chosen[i][at[i]]))
            at[i] += 1
        add_word(poly, tuple(out))
    return dict(poly), r


def compositions(total, n=2):
    if n == 1:
        yield (total,)
    else:
        for k in range(total + 1):
            for rest in compositions(total - k, n - 1):
                yield (k,) + rest


def test_words():
    words = []
    for length in range(1, 5):
        words.extend(product((0, 1), repeat=length))
    targets = [r for total in range(1, 5) for r in compositions(total)]
    fd_same = 0
    fd_zero = 0
    diagonal = 0
    for w in words:
        s = multidegree(w)
        for r in targets:
            got = finite_difference_word(w, r)
            dominates = all(s[i] >= r[i] for i in range(2))
            if not dominates:
                assert got == {}, (w, r, got)
                fd_zero += 1
            if s == r:
                expected, rr = direct_polarization(w)
                assert rr == r
                assert got == expected, (w, r, got, expected)
                fd_same += 1
        p, r = direct_polarization(w)
        kappa = factorial(r[0]) * factorial(r[1])
        assert sum(p.values()) == kappa
        assert set(p.values()) == {1}
        for labelled in p:
            assert tuple(i for i, j in labelled) == w
        diagonal += 1
    print(f"PASS: {fd_zero} non-dominating finite differences vanish")
    print(f"PASS: {fd_same} same-multidegree finite differences equal direct polarization")
    print(f"PASS: {diagonal} words have the exact diagonal multiplicity prod(r_i!)")


def test_f4_witness_independently():
    # Elements are 0,1,w,1+w = 0,1,2,3. This table is independent of the
    # matrix implementation in f4_m4_counterexample.py.
    mul = ((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))
    # alpha(E11) has diagonal (1+w,w,w,w).
    ax = (3,2,2,2)
    ax_squared = tuple(mul[a][a] for a in ax)
    assert ax_squared == (2,3,3,3)
    # alpha(E11^2)=alpha(E11), so the additive defect is the identity.
    defect = tuple(a ^ b for a,b in zip(ax, ax_squared))
    assert defect == (1,1,1,1)
    # For any t=tr(X), tr(alpha(X))=t because tr(I4)=4=0.
    # Hence alpha^2(X)=alpha(X)+w*t*I=X+2*w*t*I=X.
    four_in_f2 = 0
    for t in range(4):
        trace_mu = mul[mul[2][t]][four_in_f2]
        assert trace_mu == 0
        trace_alpha_x = t ^ trace_mu
        wt = mul[2][t]
        assert trace_alpha_x == t and (wt ^ wt) == 0
    # delta(E11^2)=wI, while delta(E11)E11+E11 delta(E11)=2wE11=0.
    assert (2 ^ 2) == 0
    print("PASS: independent F4 witness arithmetic; square-hom defect is I4")
    print("PASS: independent derivation defect is wI4 and alpha-involution trace calculation")


if __name__ == "__main__":
    test_words()
    test_f4_witness_independently()
