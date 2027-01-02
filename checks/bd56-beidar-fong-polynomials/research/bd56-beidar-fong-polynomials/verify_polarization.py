#!/usr/bin/env python3
"""Symbolic exact verification of the polarization and derivative identities.

Checks, over Z and over F_p for several explicit non-multilinear polynomials:
  (1) the combinatorial Delta_v matches the direct polynomial definition
      g(v+y) - g(v) - g(y) + g(0);
  (2) Delta_v repeated produces a nonzero multilinear-in-variables polynomial
      when the input is nonzero nonlinear modulo p;
  (3) isolation produces a nonzero homogeneous multilinear h of degree k >= 2;
  (4) the formal noncommutative derivative identity
        D_{Delta_v f} = Delta_v(D_f)
      with D_f(x; v) replacing each occurrence of x_i by v_i;
  (5) the analogous substitution identity for the left-centralizer operator L,
      where L replaces the first letter of each word by a formal phi-symbol.
All checks are exact polynomial-identity checks in the free associative algebra.
"""

import sys

from free_algebra import (clean, add_poly, substitute_letter, delta_poly,
                          delta_by_substitution, linearize,
                          isolate_homogeneous_multilinear, show_poly, degree,
                          is_multilinear_in_variables, is_homogeneous)


def reduce_poly(poly, mod=None):
    return clean(poly, mod)


def formal_derivative(poly):
    """D_f: replace each of the m positions of a word by a derivative symbol.

    Original variable x becomes ('x', name); derivative symbol becomes
    ('d', name).  D_f is a polynomial in these symbols.
    """
    out = {}
    for w, c in poly.items():
        for j in range(len(w)):
            dw = tuple(("d", ch) if i == j else ("x", ch)
                       for i, ch in enumerate(w))
            out[dw] = out.get(dw, 0) + c
    return clean(out)


def left_operator(poly):
    """L_f: replace the first letter x_i of each word by a formal phi-symbol.

    ('x', name) labels an original variable; ('p', name) labels phi(x_name).
    """
    out = {}
    for w, c in poly.items():
        if len(w) == 0:
            raise ValueError("constant term not supported for left operator")
        lw = (("p", w[0]),) + tuple(("x", ch) for ch in w[1:])
        out[lw] = out.get(lw, 0) + c
    return clean(out)


def rename_letter(poly, old, new, mod=None):
    out = {}
    for w, c in poly.items():
        nw = tuple(new if ch == old else ch for ch in w)
        out[nw] = out.get(nw, 0) + c
    return clean(out, mod)


def map_letter(poly, mapping, mod=None):
    """Apply a letter-to-letter map to every coordinate."""
    out = {}
    for w, c in poly.items():
        nw = tuple(mapping(ch) for ch in w)
        out[nw] = out.get(nw, 0) + c
    return clean(out, mod)


def check_delta_identity(poly, v, y, mod=None):
    return delta_poly(poly, v, y, mod) == delta_by_substitution(poly, v, y, mod)


def check_derivative_polarization(poly, v, y, mod=None):
    """Check D_{Delta_v f} = Delta_v(D_f) in the doubled alphabet."""
    f = clean(poly, mod)
    g = delta_poly(f, v, y, mod)
    # LHS: D_g in variables x:v -> x-coordinate v, y -> x-coordinate y.
    # In formal_derivative, old variable names are stored as ('x', name),
    # new y as ('x', y).  This is already the correct variable naming.
    lhs = formal_derivative(g)

    # RHS: start from D_f in variables ('x',ch),('d',ch); substitute v by v+y
    # in both x and d coordinates.  Use symbolic letter mapping to tokens:
    # ('x',v)->('x',v) and ('y',v)?  We instead encode X = old symbol, Y = new.
    # Rename old letters to themselves; define fresh letters for the pair
    # (v old X, v new Y) as two distinct abstract letters vX and vY.
    vX = "vX_old"
    vY = "vY_new"
    # Work in abstract letters keyed by strings for each coordinate pair.
    def encode_letter(tok, is_deriv):
        # tok is ('x',ch) or ('d',ch)
        kind, ch = tok
        if ch == v:
            if kind == "x":
                # substitution v = X + Y as a polynomial expansion is needed;
                # use delta_by_substitution directly on D_f with respect to v?
                pass
            return None
        return (kind, ch)
    # Simpler: direct polynomial evaluation of the formula using substitution
    # v -> (X+Y) in monomial evaluation cannot be represented as a word
    # substitution because v is replaced by a sum.  Instead use the following
    # equivalent free-algebra identity obtained by applying the same
    # combinatorial polarization to each occurrence of x_v and d_v:
    # We check directly that line-by-line the coefficients of words in
    # D_g equal the expression below computed by expanding v->X+Y.
    #
    # Build D_f as a polynomial in abstract symbols ('x',ch),('d',ch).  For a
    # word, substituting ('x',v)->X+Y expands to two choices per occurrence;
    # this is exactly delta_by_substitution of D_f with respect to letter
    # ('x',v)?  No: delta_by_substitution replaces one letter by ONE letter y;
    # here x_v+y appears linearly in each word and D_f is multilinear in the
    # x/d symbols (each old position gives one of x_v or d_v).  Therefore
    # substituting x_v -> X+Y and d_v -> dX+dY, expanding, then taking the
    # difference term with one X and one Y is the mixed polarization:
    # Delta on the pair (x_v, d_v) simultaneously.  We compute it explicitly:
    def expand_sum_letter(poly_in, old, repl1, repl2, mod):
        """Expand old -> repl1 + repl2 in a letter polynomial."""
        out = {}
        for w, c in poly_in.items():
            terms = [()]
            for ch in w:
                if ch == old:
                    choices = [(ch1,) for ch1 in (repl1, repl2)]
                else:
                    choices = [(ch,)]
                new_terms = []
                for u in terms:
                    for choice in choices:
                        new_terms.append(u + choice)
                terms = new_terms
            for u in terms:
                nv = out.get(u, 0) + c
                if mod is not None:
                    nv %= mod
                if nv:
                    out[u] = nv
                elif u in out:
                    del out[u]
        return clean(out, mod)

    # Abstract letters for x_v and d_v: Xv,Yv and dXv,dYv.  Other letters keep
    # the form ('x',ch) / ('d',ch); the new variable y in g uses ('x',y),
    # ('d',y).  In g, old v was renamed? delta_poly keeps v and adds y; so
    # in D_g the old occurrences are still labelled v.  We identify old v with
    # Xv and new y with Yv.
    def abstract(poly_in):
        out = {}
        for w, c in poly_in.items():
            nw = []
            for tok in w:
                kind, ch = tok
                if ch == v and kind == "x":
                    nw.append(("x", "Xv"))
                elif ch == v and kind == "d":
                    nw.append(("d", "Xv"))
                elif ch == y and kind == "x":
                    nw.append(("x", "Yv"))
                elif ch == y and kind == "d":
                    nw.append(("d", "Yv"))
                else:
                    nw.append(tok)
            out[tuple(nw)] = out.get(tuple(nw), 0) + c
        return clean(out, mod)

    lhs_abs = abstract(lhs)

    # RHS: D_f with x_v occurrences allowed to be xv or yv, and d_v allowed
    # dxv or dyv; subtract pure-xv, pure-yv, and add zero (which vanishes).
    # Because D_f is linear in each occurrence of the old letter v (it is
    # exactly of the form sum over positions; each word has at most one
    # occurrence of v? A word of f may have multiple v occurrences!)
    # General expansion: expand every occurrence of ('x',v) to xv or yv and
    # every occurrence of ('d',v) to dxv or dyv.  Then subtract terms using
    # only xv/dxv, terms using only yv/dyv, and add terms with neither (0).
    # But the identity for D_g holds term-by-term, so this expansion is exact.
    Df = formal_derivative(f)
    expanded = {}
    for w, c in Df.items():
        choices_per_pos = []
        for tok in w:
            kind, ch = tok
            if ch == v:
                if kind == "x":
                    choices_per_pos.append([("x", "Xv"), ("x", "Yv")])
                else:
                    choices_per_pos.append([("d", "Xv"), ("d", "Yv")])
            else:
                choices_per_pos.append([tok])
        terms = [()]
        for choices in choices_per_pos:
            terms = [u + (ch1,) for u in terms for ch1 in choices]
        for u in terms:
            expanded[u] = expanded.get(u, 0) + c

    def uses_only(poly_in, label):
        out = {}
        for w, c in poly_in.items():
            good = True
            for kind, ch in w:
                if ch in ("Xv", "Yv"):
                    if ch != label:
                        good = False
                        break
            if good:
                out[w] = c
        return out

    pure_X = uses_only(expanded, "Xv")
    pure_Y = uses_only(expanded, "Yv")
    mixed = add_poly(expanded, pure_X, mod, scale=-1)
    mixed = add_poly(mixed, pure_Y, mod, scale=-1)
    # Terms using neither Xv nor Yv survive in mixed? Only if word has no v
    # coordinates; but D_f words all originate from f words; f may have no v
    # in a word, then neither; such terms should cancel because we added
    # D_f(0;0)? The formula delta = f(v+y)-f(v)-f(y)+f(0) for linear-in-v
    # parts cancels pure and zero? Check: terms independent of v: appear in
    # expanded as pure_X and pure_Y (since no v choices) and survive
    # expanded - pure_X - pure_Y = -term, not zero.  Wait formula is
    # g(v+y)-g(v)-g(y)+g(0); for independent g, g-g-g+g=0, so the +g(0)
    # term is needed! D_f(0;0) retains words independent of v with both x and
    # d letters? If an old variable v absent, setting v=0 does not zero word;
    # so D_f at v=0 includes those.  We must add independent-of-v terms.
    # In our situation f may have multiple variables; include them:
    independent = {}
    for w, c in expanded.items():
        if all(ch not in ("Xv", "Yv") for kind, ch in w):
            independent[w] = c
    # expanded contains each independent word once (pure_X=pure_Y=all of them)
    # subtract pure_X and pure_Y removes twice; add independent once -> zero.
    mixed = add_poly(mixed, independent, mod, scale=1)
    return lhs_abs == clean(mixed, mod)


def check_left_polarization(poly, v, y, mod=None):
    """Check L(Delta_v f) equals the additivity-compatible polarization of L(f)."""
    f = clean(poly, mod)
    g = delta_poly(f, v, y, mod)
    Lg = left_operator(g)

    def abstract(poly_in):
        out = {}
        for w, c in poly_in.items():
            nw = []
            for tok in w:
                kind, ch = tok
                if ch == v:
                    nw.append((kind, "Xv" if kind == "x" else "P_Xv"))
                elif ch == y:
                    nw.append((kind, "Yv" if kind == "x" else "P_Yv"))
                else:
                    nw.append(tok)
            out[tuple(nw)] = out.get(tuple(nw), 0) + c
        return clean(out, mod)

    lhs_abs = abstract(Lg)

    Lf = left_operator(f)
    # L(f) is polynomial in old x-symbols and phi-symbols p_ch.  Substitute
    # x_v -> xv+yv and p_v -> P_Xv + P_Yv (additivity of phi); expand.
    expanded = {}
    for w, c in Lf.items():
        choices_per_pos = []
        for kind, ch in w:
            if ch == v:
                if kind == "x":
                    choices_per_pos.append([("x", "Xv"), ("x", "Yv")])
                else:
                    choices_per_pos.append([("p", "P_Xv"), ("p", "P_Yv")])
            else:
                choices_per_pos.append([(kind, ch)])
        terms = [()]
        for choices in choices_per_pos:
            terms = [u + (ch1,) for u in terms for ch1 in choices]
        for u in terms:
            expanded[u] = expanded.get(u, 0) + c

    # Need the analogous inclusion-exclusion for words independent of v:
    # Setting v=0 and p_v=0 kills words containing v; words not containing v
    # survive.  L(f) at v=0 with p_v=0 is the sum of terms independent of v.
    pure_X = {}
    pure_Y = {}
    independent = {}
    for w, c in expanded.items():
        has_X = any(ch in ("Xv", "P_Xv") for kind, ch in w)
        has_Y = any(ch in ("Yv", "P_Yv") for kind, ch in w)
        if not has_Y:
            pure_X[w] = c
        if not has_X:
            pure_Y[w] = c
        if not has_X and not has_Y:
            independent[w] = c
    mixed = add_poly(expanded, pure_X, mod, scale=-1)
    mixed = add_poly(mixed, pure_Y, mod, scale=-1)
    mixed = add_poly(mixed, independent, mod, scale=1)
    return lhs_abs == clean(mixed, mod)


def main():
    from free_algebra import examples
    primes = [0, 2, 3, 5, 7]
    n_checks = 0
    failures = 0
    print("== Symbolic polarization, derivative and left-centralizer checks ==")
    for name, f in examples():
        for p in primes:
            mod = None if p == 0 else p
            fmod = clean(f, mod)
            if not fmod:
                continue
            # Check Delta_v equals direct definition for every variable used.
            vars_here = sorted({ch for w in fmod for ch in w})
            for v in vars_here:
                y = "z_test"
                ok = check_delta_identity(fmod, v, y, mod)
                n_checks += 1
                if not ok:
                    print(f"FAIL delta identity f={name} p={p} v={v}")
                    failures += 1
            # Linearize and isolate.
            g, steps = linearize(fmod, mod)
            if not g:
                # Could happen only if f nonlinear part vanishes mod p.
                if degree(fmod) >= 2:
                    # check whether all degree >=2 monomials vanish mod p
                    nl = {w: c for w, c in fmod.items() if len(w) >= 2}
                    if nl:
                        print(f"FAIL nonzero nonlinear vanished f={name} p={p}")
                        failures += 1
                continue
            h, S, w0, c0 = isolate_homogeneous_multilinear(g, mod)
            coeff_ok = (c0 != 0) if p == 0 else (c0 % p != 0)
            has_nonlinear = any(len(w) >= 2 for w in fmod)
            if has_nonlinear:
                ok = (bool(h) and is_multilinear_in_variables(h)
                      and is_homogeneous(h) and degree(h) >= 2 and coeff_ok)
                n_checks += 1
                if not ok:
                    print(f"FAIL output form f={name} p={p} h={show_poly(h)}")
                    failures += 1
            # Derivative and left-operator identities along each Delta step.
            cur = fmod
            used = set()
            for w in cur:
                used.update(w)
            fresh_idx = 0
            for (chosen, fresh, _n) in steps:
                okd = check_derivative_polarization(cur, chosen, fresh, mod)
                okl = check_left_polarization(cur, chosen, fresh, mod)
                n_checks += 2
                if not okd:
                    print(f"FAIL derivative polarization f={name} p={p} step={chosen}->{fresh}")
                    failures += 1
                if not okl:
                    print(f"FAIL left polarization f={name} p={p} step={chosen}->{fresh}")
                    failures += 1
                cur = delta_poly(cur, chosen, fresh, mod)
            print(f"  f={name:30s} p={p} steps={len(steps)} deg(f)={degree(fmod)} "
                  f"deg(h)={degree(h)} h={show_poly(h)}")
    print(f"total exact symbolic checks: {n_checks}")
    if failures:
        print(f"FAILURES: {failures}")
        sys.exit(1)
    print("ALL SYMBOLIC POLARIZATION CHECKS PASSED")


if __name__ == "__main__":
    main()
