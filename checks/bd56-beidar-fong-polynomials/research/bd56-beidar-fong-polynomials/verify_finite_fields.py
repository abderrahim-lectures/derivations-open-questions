#!/usr/bin/env python3
"""Exact finite-field verification of the characteristic obstruction in
Benkovic--Eremita 2004, Example 3.4.

For F = F_{p^s} of order n = p^s, every additive map phi: F -> F satisfies
phi(x^n) = phi(x) x^{n-1}, because x^n = x and x^{n-1} = 1 for x != 0.
The left centralizers x -> a x are exactly n maps.  The additive maps form an
F_p-vector space of dimension s^2, so there are p^{s^2} additive maps; for
s >= 2 there are non-left-centralizer examples.

All computations use exact integer vectors modulo p.
"""

import itertools
import sys


class PrimeField:
    def __init__(self, p, s, irred):
        self.p = p
        self.s = s
        self.n = p ** s
        self.irred = tuple(irred)  # monic of degree s, irred[0..s-1] coeffs
        self.elements = [self.decode(x) for x in range(self.n)]
        self.add = [[self.encode([(a[i] + b[i]) % p for i in range(s)])
                     for b in self.elements] for a in self.elements]
        self.neg = [self.encode([(-a[i]) % p for i in range(s)])
                    for a in self.elements]
        self.zero = self.encode([0] * s)
        self.one = self.encode([1] + [0] * (s - 1))
        self.mul_table = [[self.mul(a, b) for b in range(self.n)]
                          for a in range(self.n)]
        # powers x^n
        self.pow_n = []
        for x in range(self.n):
            acc = self.one
            for _ in range(self.n):
                acc = self.mul_table[acc][x]
            self.pow_n.append(acc)

    def encode(self, digs):
        x = 0
        for d in digs:
            x = x * self.p + (d % self.p)
        return x

    def decode(self, x):
        digs = [0] * self.s
        for i in range(self.s - 1, -1, -1):
            digs[i] = x % self.p
            x //= self.p
        return tuple(digs)

    def mul(self, a, b):
        p, s = self.p, self.s
        da = self.elements[a]
        db = self.elements[b]
        prod = [0] * (2 * s - 1)
        for i, ca in enumerate(da):
            if ca == 0:
                continue
            for j, cb in enumerate(db):
                if cb == 0:
                    continue
                prod[i + j] = (prod[i + j] + ca * cb) % p
        # Reduce high powers using w^s = -sum_{k=0}^{s-1} irred[k] w^k.
        for deg in range(2 * s - 2, s - 1, -1):
            c = prod[deg]
            if c:
                # w^deg = w^{deg-s} * w^s
                for k in range(s):
                    prod[deg - s + k] = (prod[deg - s + k]
                                         - c * self.irred[k]) % p
        return self.encode(prod[:s])


def add_vec(F, a, b):
    return F.add[a][b]


def scalar_vec(F, c, a):
    out = 0
    for _ in range(c):
        out = add_vec(F, out, a)
    return out


def linear_combination(F, coeffs, imgs):
    out = F.zero
    for c, img in zip(coeffs, imgs):
        out = add_vec(F, out, scalar_vec(F, c, img))
    return out


def run_field(p, s, irred):
    F = PrimeField(p, s, irred)
    N = F.n
    pow_nm1 = []
    for x in range(N):
        acc = F.one
        for _ in range(N - 1):
            acc = F.mul_table[acc][x]
        pow_nm1.append(acc)
    total_maps = p ** (s * s)
    ident_count = 0
    left_count = 0
    non_left_witness = None
    for imgs in itertools.product(range(N), repeat=s):
        # phi(w^i) = imgs[i]. Check phi on every x.
        def phi(x):
            return linear_combination(F, F.elements[x], imgs)
        ok = True
        for x in range(N):
            # phi(x^N) == phi(x) * x^{N-1}
            lhs = phi(F.pow_n[x])
            if x == 0:
                rhs = 0
            else:
                rhs = F.mul_table[phi(x)][pow_nm1[x]]
            if lhs != rhs:
                ok = False
                break
        if ok:
            ident_count += 1
            # Is it left multiplication x -> a x?
            # It suffices to test on all x.
            is_left = False
            for a in range(N):
                if all(phi(x) == F.mul_table[a][x] for x in range(N)):
                    is_left = True
                    break
            if is_left:
                left_count += 1
            elif non_left_witness is None:
                non_left_witness = imgs
    print(f"  F_{p}^{s} (order {N}, basis 1,w,...,w^{s-1}, irred={irred}): "
          f"additive maps={total_maps}, identity-check passes={ident_count}, "
          f"left centralizers={left_count}, non-left={total_maps-left_count}, "
          f"witness_imgs={non_left_witness}")
    return ident_count, total_maps, left_count


def main():
    print("== Exact finite-field check of Benkovic--Eremita Example 3.4 ==")
    cases = [
        (2, 2, (1, 1)),      # w^2 + w + 1
        (2, 3, (1, 1, 0)),   # w^3 + w + 1
        (2, 4, (1, 0, 0, 1)),# w^4 + w + 1
        (3, 2, (1, 0)),      # w^2 + 1 over F_3
        (3, 3, (1, 2, 0)),   # w^3 + 2 w + 1 over F_3
    ]
    failures = 0
    for p, s, irred in cases:
        ident, total, left = run_field(p, s, irred)
        if ident != total or left != p ** s:
            failures += 1
    if failures:
        print(f"FAILURES: {failures}")
        sys.exit(1)
    print("ALL FINITE-FIELD EXAMPLE 3.4 CHECKS PASSED")


if __name__ == "__main__":
    main()
