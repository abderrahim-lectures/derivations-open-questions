#!/usr/bin/env python3
"""Exact finite-dimensional Magnus quotient check for C[F_2].

Let R_3 = C<x,y>/(all words of length >= 3), basis
    {1, x, y, x^2, xy, yx, y^2}.
The assignments a -> 1+x, b -> 1+y extend to an algebra homomorphism
Phi: C[F_2] -> R_3 because 1+x and 1+y are invertible in R_3.  We verify:
  * R_3 is associative on all 7^3 basis triples;
  * (1+x)(1-x+x^2)=1 and (1+y)(1-y+y^2)=1;
  * [1+x,1+y] = xy - yx is nonzero;
  * J(R_3) = span{uv : u circ v = 0} = {0}, certified by the exact
    Groebner basis of the degree-two Jordan-orthogonality equations.
Consequently C[F_2] is not algebraically zJpd: [delta_a,delta_b] is not in
the algebraic span of Jordan-zero products.  The Banach-space completion
ell^1(F_2) is different because it uses the closed span; see the report.
"""
import sympy as sp

BASIS = ["", "x", "y", "xx", "xy", "yx", "yy"]
INDEX = {w: i for i, w in enumerate(BASIS)}


def mul_word(u, v):
    w = u + v
    if len(w) >= 3:
        return None
    return w


def mult_table():
    table = [[None] * len(BASIS) for _ in BASIS]
    for i, u in enumerate(BASIS):
        for j, v in enumerate(BASIS):
            w = mul_word(u, v)
            table[i][j] = INDEX[w] if w is not None else None
    return table


def mul_vec(u, v, table):
    out = [0] * len(BASIS)
    for i, ui in enumerate(u):
        if ui == 0:
            continue
        for j, vj in enumerate(v):
            if vj == 0:
                continue
            k = table[i][j]
            if k is not None:
                out[k] += ui * vj
    return out


def one():
    v = [0] * len(BASIS)
    v[INDEX[""]] = 1
    return v


def elem(terms):
    v = [0] * len(BASIS)
    for w, c in terms.items():
        v[INDEX[w]] += c
    return v


def main():
    print("BD-13 exact Magnus quotient R_3 check for algebraic C[F_2]")
    table = mult_table()
    # Associativity on all basis triples.
    for i in range(len(BASIS)):
        ei = [0] * len(BASIS)
        ei[i] = 1
        for j in range(len(BASIS)):
            ej = [0] * len(BASIS)
            ej[j] = 1
            for k in range(len(BASIS)):
                ek = [0] * len(BASIS)
                ek[k] = 1
                lhs = mul_vec(mul_vec(ei, ej, table), ek, table)
                rhs = mul_vec(ei, mul_vec(ej, ek, table), table)
                if lhs != rhs:
                    raise AssertionError(f"nonassociative triple {(i, j, k)}")
    print("  R_3 associative on all 7^3 = 343 basis triples")

    # Inverses of 1+x and 1+y.
    inv_x = elem({"": 1, "x": -1, "xx": 1})
    inv_y = elem({"": 1, "y": -1, "yy": 1})
    one_vec = one()
    if mul_vec(elem({"": 1, "x": 1}), inv_x, table) != one_vec:
        raise AssertionError("1+x inverse failed")
    if mul_vec(elem({"": 1, "y": 1}), inv_y, table) != one_vec:
        raise AssertionError("1+y inverse failed")
    print("  (1+x)(1-x+x^2)=1 and (1+y)(1-y+y^2)=1")

    # Commutator [1+x,1+y] = xy - yx.
    ax = elem({"": 1, "x": 1})
    by = elem({"": 1, "y": 1})
    comm = [x - y for x, y in zip(mul_vec(ax, by, table), mul_vec(by, ax, table))]
    target = elem({"xy": 1, "yx": -1})
    if comm != target or not any(comm):
        raise AssertionError("commutator image is not xy-yx")
    print("  Phi([delta_a,delta_b]) = [1+x,1+y] = xy - yx != 0")

    # Degree-two part of uv+vu for u1=ax+by, v1=cx+dy:
    # scalar equations ac=0, bd=0, ad+bc=0.  Exact Groebner certificate that
    # over C these force ad=0, bc=0, hence u1 v1 = 0.
    a, b, c, d = sp.symbols("a b c d")
    ideal = [a * c, b * d, a * d + b * c]
    G = sp.groebner(ideal, a, b, c, d, order="grevlex")
    for poly in [a * c, b * d, (a * d) ** 2, a * d + b * c]:
        rem = G.reduce(poly)[1]
        if rem != 0:
            raise AssertionError(f"Groebner reduction failed for {poly}: {rem}")
    # ad^2 in the ideal and ad+bc in the ideal; over C, (ad)^2=0 => ad=0,
    # then bc=0, and ac=bd=0; so all degree-two products vanish.
    print("  degree-two Jordan equations ac=0, bd=0, ad+bc=0; "
          "Groebner basis proves ad^2 in ideal, hence uv=0 over C")
    print("  therefore J(R_3)={0}, while [delta_a,delta_b] maps to xy-yx != 0")
    print("ALL MAGNUS QUOTIENT CHECKS PASSED")


if __name__ == "__main__":
    main()
