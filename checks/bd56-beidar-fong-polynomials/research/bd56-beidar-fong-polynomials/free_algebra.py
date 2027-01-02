#!/usr/bin/env python3
"""Exact arithmetic in a free associative algebra over Z or F_p.

A polynomial is a dict {word_tuple: integer_coefficient}, where a word is a
tuple of variable names (strings).  All operations are exact integers; modulo a
prime p coefficients are reduced canonically to 0..p-1.  No floating point and
no randomization are used.
"""

from collections import Counter


def clean(poly, mod=None):
    out = {}
    for w, c in poly.items():
        if mod is not None:
            c %= mod
        if c:
            out[tuple(w)] = c
    return out


def add_poly(a, b, mod=None, scale=1):
    out = dict(a)
    for w, c in b.items():
        nc = out.get(w, 0) + scale * c
        if mod is not None:
            nc %= mod
        if nc:
            out[w] = nc
        elif w in out:
            del out[w]
    return out


def substitute_letter(poly, letter, replacement, mod=None):
    """Substitute one letter by a monomial word or by a polynomial."""
    if isinstance(replacement, dict):
        out = {}
        for w, c in poly.items():
            terms = {(): c}
            for ch in w:
                if ch == letter:
                    new = {}
                    for u, cu in terms.items():
                        for v, cv in replacement.items():
                            nw = u + v
                            nv = new.get(nw, 0) + cu * cv
                            if mod is not None:
                                nv %= mod
                            if nv:
                                new[nw] = nv
                            elif nw in new:
                                del new[nw]
                    terms = new
                else:
                    terms = {u + (ch,): cu for u, cu in terms.items()}
            for u, cu in terms.items():
                nv = out.get(u, 0) + cu
                if mod is not None:
                    nv %= mod
                if nv:
                    out[u] = nv
                elif u in out:
                    del out[u]
        return out
    repl = tuple(replacement)
    out = {}
    for w, c in poly.items():
        terms = [()]
        for ch in w:
            if ch == letter:
                terms = [u + repl for u in terms]
            else:
                terms = [u + (ch,) for u in terms]
        for u in terms:
            nv = out.get(u, 0) + c
            if mod is not None:
                nv %= mod
            if nv:
                out[u] = nv
            elif u in out:
                del out[u]
    return out


def zero_letter(poly, letter):
    """Set one letter equal to 0."""
    return {w: c for w, c in poly.items() if letter not in w}


def delta_poly(poly, v, y, mod=None):
    """The polarizer Delta_v g = g(v+y) - g(v) - g(y) + g(0).

    The other variables stay fixed, v is an old letter and y is a fresh letter.
    Terms are words of length equal to the original word length.  For a word
    with k >= 2 occurrences of v, all nonempty proper subsets of the k
    occurrences are replaced by y.  Words with 0 or 1 occurrence of v cancel.
    """
    out = {}
    for w, c in poly.items():
        if mod is not None:
            c %= mod
            if c == 0:
                continue
        positions = [i for i, ch in enumerate(w) if ch == v]
        k = len(positions)
        if k < 2:
            continue
        for mask in range(1, (1 << k) - 1):
            letters = list(w)
            for j in range(k):
                if (mask >> j) & 1:
                    letters[positions[j]] = y
            nw = tuple(letters)
            nv = out.get(nw, 0) + c
            if mod is not None:
                nv %= mod
            if nv:
                out[nw] = nv
            elif nw in out:
                del out[nw]
    return clean(out, mod)


def expand_letter_sum(poly, old, letter1, letter2, mod=None):
    """Expand every occurrence of old to the sum (letter1 + letter2)."""
    out = {}
    for w, c in poly.items():
        terms = [()]
        for ch in w:
            if ch == old:
                terms = [u + (letter1,) for u in terms] + \
                        [u + (letter2,) for u in terms]
            else:
                terms = [u + (ch,) for u in terms]
        for u in terms:
            nv = out.get(u, 0) + c
            if mod is not None:
                nv %= mod
            if nv:
                out[u] = nv
            elif u in out:
                del out[u]
    return clean(out, mod)


def delta_by_substitution(poly, v, y, mod=None):
    """Direct definition of Delta_v g via g(v+y) - g(v) - g(y) + g(0)."""
    plus = expand_letter_sum(poly, v, v, y, mod)
    minus_v = poly
    minus_y = substitute_letter(poly, v, (y,), mod)
    at_zero = zero_letter(poly, v)
    out = add_poly(plus, minus_v, mod, scale=-1)
    out = add_poly(out, minus_y, mod, scale=-1)
    out = add_poly(out, at_zero, mod, scale=1)
    return clean(out, mod)


def linearize(poly, mod=None):
    """Iteratively polarize repeated variables until every variable has
    degree at most one in every monomial.

    Returns (g, steps).  steps lists (chosen_variable, fresh_variable,
    number_of_monomials_after_step).
    """
    poly = clean(poly, mod)
    steps = []
    fresh_counter = 0
    used = set()
    for w in poly:
        used.update(w)
    while True:
        repeated = {}
        for w in poly:
            for ch, d in Counter(w).items():
                if d >= 2:
                    repeated[ch] = max(repeated.get(ch, 0), d)
        if not repeated:
            break
        v = sorted(repeated)[0]
        fresh_counter += 1
        y = "y%d" % fresh_counter
        while y in used:
            fresh_counter += 1
            y = "y%d" % fresh_counter
        used.add(y)
        poly = delta_poly(poly, v, y, mod)
        steps.append((v, y, len(poly)))
        if not poly:
            break
    return poly, steps


def isolate_homogeneous_multilinear(poly, mod=None):
    """Isolate a nonzero homogeneous multilinear component.

    Choose a shortest monomial with nonzero coefficient, keep only monomials
    whose variable support is contained in its support (set all other
    variables to zero).  By shortest length, every surviving monomial has the
    same length and uses exactly the same variables once each.
    """
    poly = clean(poly, mod)
    if not poly:
        return {}, set(), None, None
    w0 = min(poly, key=lambda w: (len(w), w))
    support = set(w0)
    h = {w: c for w, c in poly.items() if set(w) <= support}
    return clean(h, mod), support, w0, h[w0]


def show_poly(poly):
    if not poly:
        return "0"
    parts = []
    for w in sorted(poly, key=lambda t: (len(t), t)):
        c = poly[w]
        word = "".join(w) if w else "1"
        parts.append(f"{c}*{word}")
    return " + ".join(parts)


def degree(poly):
    if not poly:
        return -1
    return max(len(w) for w in poly)


def is_multilinear_in_variables(poly):
    return all(len(set(w)) == len(w) for w in poly)


def is_homogeneous(poly):
    if not poly:
        return True
    return len({len(w) for w in poly}) == 1


def examples():
    return [
        ("a a - b b", {("a", "a"): 1, ("b", "b"): -1}),
        ("a a b - a b a", {("a", "a", "b"): 1, ("a", "b", "a"): -1}),
        ("a a + a a b", {("a", "a"): 1, ("a", "a", "b"): 1}),
        ("a a + 2 a a b c c c", {("a", "a"): 1,
                                  ("a", "a", "b", "c", "c", "c"): 2}),
        ("a a b - b b a + 3 a b c",
         {("a", "a", "b"): 1, ("b", "b", "a"): -1, ("a", "b", "c"): 3}),
        ("a^3 + a^2", {("a", "a", "a"): 1, ("a", "a"): 1}),
        ("a^3 - b^2 c^2", {("a", "a", "a"): 1,
                            ("b", "b", "c", "c"): -1}),
        ("linear only: 3a - 2b", {("a",): 3, ("b",): -2}),
    ]
