#!/usr/bin/env python3
"""Exhaustive exact checks of the polarization reduction on finite rings.

For selected finite associative F_q-algebras A and polynomials f, we enumerate
EVERY F_q-linear (= additive) map alpha : A -> A, determine which maps preserve
f, and verify that every f-preserving map also preserves the homogeneous
multilinear polynomial h produced by linearize + isolate_homogeneous_multilinear.
All arithmetic is exact finite-field arithmetic.
"""

import itertools
import sys
import time

from free_algebra import (clean, linearize, isolate_homogeneous_multilinear,
                          show_poly, degree)


def encode(digits, q):
    x = 0
    for d in digits:
        x = x * q + (d % q)
    return x


def decode(x, n, q):
    digs = [0] * n
    for i in range(n - 1, -1, -1):
        digs[i] = x % q
        x //= q
    return tuple(digs)


class FiniteAlg:
    def __init__(self, name, q, basis_products):
        self.name = name
        self.q = q
        self.n = len(basis_products)
        n = self.n
        self.size = q ** n
        self.elements = [decode(x, n, q) for x in range(self.size)]
        self.mult = [[0] * self.size for _ in range(self.size)]
        for x, dx in enumerate(self.elements):
            for y, dy in enumerate(self.elements):
                out = [0] * n
                for i in range(n):
                    if dx[i] == 0:
                        continue
                    for j in range(n):
                        if dy[j] == 0:
                            continue
                        c = dx[i] * dy[j] % q
                        prod = basis_products[i][j]
                        for k in range(n):
                            out[k] = (out[k] + c * prod[k]) % q
                self.mult[x][y] = encode(out, q)
        self.add = [[0] * self.size for _ in range(self.size)]
        for x, dx in enumerate(self.elements):
            for y, dy in enumerate(self.elements):
                self.add[x][y] = encode([(dx[i] + dy[i]) % q for i in range(n)], q)

    def eval_word(self, word, env):
        acc = None
        for var in word:
            v = env[var]
            acc = v if acc is None else self.mult[acc][v]
        return acc

    def eval_poly_env(self, poly, env):
        total = 0
        q = self.q
        for w, c in poly.items():
            term = self.eval_word(w, env)
            for _ in range(c % q):
                total = self.add[total][term]
        return total


def images_of_linear_map(A, imgs):
    out = [0] * A.size
    for x in range(A.size):
        d = A.elements[x]
        y = 0
        for i, di in enumerate(d):
            for _ in range(di):
                y = A.add[y][imgs[i]]
        out[x] = y
    return out


def precompute_tuple_table(A, poly, variables):
    table = []
    for tup in itertools.product(range(A.size), repeat=len(variables)):
        env = {v: tup[i] for i, v in enumerate(variables)}
        table.append((tup, A.eval_poly_env(poly, env)))
    return table


def evaluate_poly_on_images(A, poly, variables, cache, tup):
    env = {v: cache[tup[i]] for i, v in enumerate(variables)}
    return A.eval_poly_env(poly, env)


def preserves_fast(A, poly, variables, table, cache):
    for tup, val in table:
        if cache[val] != evaluate_poly_on_images(A, poly, variables, cache, tup):
            return False
    return True


def run_case(A, label, poly_letters, p, verbose=True):
    assert A.q == p
    vars_f = sorted({ch for w in poly_letters for ch in w})
    poly = {w: c % p for w, c in poly_letters.items() if c % p}
    g, steps = linearize(poly, p)
    if not g:
        if verbose:
            print(f"  {A.name:8s} f={label:24s} p={p} status=linearization_zero")
        return (0, 0, 0)
    h, S, w0, c0 = isolate_homogeneous_multilinear(g, p)
    if not h or degree(h) < 2:
        if verbose:
            print(f"  {A.name:8s} f={label:24s} p={p} status=h_deg_lt_2 h={show_poly(h)}")
        return (0, 0, 0)
    vars_h = sorted(S)
    t_f = precompute_tuple_table(A, poly, vars_f)
    t_h = precompute_tuple_table(A, h, vars_h)
    count_f = 0
    both = 0
    failures = 0
    t0 = time.time()
    for imgs in itertools.product(range(A.size), repeat=A.n):
        cache = images_of_linear_map(A, imgs)
        if not preserves_fast(A, poly, vars_f, t_f, cache):
            continue
        count_f += 1
        if not preserves_fast(A, h, vars_h, t_h, cache):
            failures += 1
        else:
            both += 1
    el = time.time() - t0
    if verbose:
        print(f"  {A.name:8s} f={label:24s} p={p} status={'ok' if failures==0 else 'FAIL'} "
              f"deg(h)={degree(h)} |A|={A.size} r_f={len(vars_f)} r_h={len(vars_h)} "
              f"f_preserving={count_f} both={both} time={el:.2f}s h={show_poly(h)}")
    return count_f, both, failures


def main():
    def mult_mat(i, j):
        ri, ci = divmod(i, 2)
        rj, cj = divmod(j, 2)
        if ci != rj:
            return (0, 0, 0, 0)
        k = ri * 2 + cj
        return tuple(1 if t == k else 0 for t in range(4))
    M2F2 = FiniteAlg("M2(F2)", 2,
                     [[mult_mat(i, j) for j in range(4)] for i in range(4)])

    coords = [(0, 0), (0, 1), (1, 1)]
    def t2_mult(i, j):
        ri, ci = coords[i]
        rj, cj = coords[j]
        if ci != rj:
            return (0, 0, 0)
        key = (ri, cj)
        try:
            k = coords.index(key)
        except ValueError:
            return (0, 0, 0)
        return tuple(1 if t == k else 0 for t in range(3))
    T2F2 = FiniteAlg("T2(F2)", 2,
                     [[t2_mult(i, j) for j in range(3)] for i in range(3)])
    T2F3 = FiniteAlg("T2(F3)", 3,
                     [[t2_mult(i, j) for j in range(3)] for i in range(3)])

    cases = [
        ("a^2", {("a", "a"): 1}),
        ("a^2 - b^2", {("a", "a"): 1, ("b", "b"): -1}),
        ("a^2 + a^2 b", {("a", "a"): 1, ("a", "a", "b"): 1}),
        ("a^2 b - a b a", {("a", "a", "b"): 1, ("a", "b", "a"): -1}),
        ("a^3 + a^2", {("a", "a", "a"): 1, ("a", "a"): 1}),
        ("a^2 + 2 a^2 b c^3", {("a", "a"): 1,
                               ("a", "a", "b", "c", "c", "c"): 2}),
    ]

    total_failures = 0
    print("== Exhaustive F_q-linear maps on T_2(F_2) (2^9 = 512 maps) ==")
    for label, f in cases:
        cf, both, fail = run_case(T2F2, label, f, 2)
        total_failures += fail

    print("== Exhaustive F_q-linear maps on T_2(F_3) (3^9 = 19683 maps) ==")
    for label, f in cases[:5]:
        cf, both, fail = run_case(T2F3, label, f, 3)
        total_failures += fail

    print("== Exhaustive F_q-linear maps on M_2(F_2) (2^16 = 65536 maps) ==")
    for label, f in cases[:5]:
        cf, both, fail = run_case(M2F2, label, f, 2)
        total_failures += fail

    if total_failures:
        print(f"FAILURES: {total_failures}")
        sys.exit(1)
    print("ALL FINITE-RING POLARIZATION CHECKS PASSED")


if __name__ == "__main__":
    main()
