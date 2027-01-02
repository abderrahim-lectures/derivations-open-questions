#!/usr/bin/env python3
"""Exact finite-field enumeration of the T_2(K) degree-3 classification criterion.

For p = 2,3,5,7,11,13 and every projective nonzero coefficient vector
(c1,...,c5,c6), c6=-(c1+...+c5), this script builds the 12x4 matrix C of
Part 2, computes rank C and tests membership of the two standard-form row
vectors in rowspace(C), and checks the closed polynomial criterion
(Q != 0 or (X=Y=Z and not alternating)) for odd p.  It also checks the exact
counts p^4-p^2, p^2-1, p+1, p^3+p^2, 1 for odd p.
All arithmetic is exact modulo p; no randomness or floating point.
"""
from itertools import product

def rref(rows, p, ncols=4):
    rows = [[x % p for x in row] for row in rows]
    rows = [r for r in rows if any(r)]
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % p for j in range(ncols)]
        r += 1
        if r == len(rows):
            break
    return rows[:r]

def in_span(v, basis, p):
    v = [x % p for x in v]
    for row in basis:
        pc = next(j for j, x in enumerate(row) if x % p)
        if v[pc] % p:
            f = v[pc]
            v = [(v[j] - f * row[j]) % p for j in range(len(v))]
    return all(x % p == 0 for x in v)

def Cmat(c, p):
    c1, c2, c3, c4, c5 = c
    rows = [
        [-2*(c1+c3), -(c2+c4), 0, 0],
        [-2*(c2+c5), c2+c3+c4+c5, 0, 0],
        [-c1, -(c3+c4), -(c2+c5), -c1],
        [-c2, c1+c2+c3+c4, -(c1+c3), -c2],
        [2*(c1+c2+c3+c5), -(c3+c5), 0, 0],
        [-c3, -(c1+c2), c1+c2+c3+c5, -c3],
        [-c5, -(c1+c2), c1+c2+c3+c5, -c5],
        [0, 0, -(c3+c5), -2*(c1+c2)],
        [-c4, c1+c2+c3+c4, -(c1+c3), -c4],
        [c1+c2+c3+c4+c5, -(c3+c4), -(c2+c5), c1+c2+c3+c4+c5],
        [0, 0, c2+c3+c4+c5, -2*(c3+c4)],
        [0, 0, -(c2+c4), 2*(c1+c2+c3+c4)],
    ]
    return [[x % p for x in row] for row in rows]

def main():
    print("Exact projective T_2(F_p) classification criterion for p=2,3,5,7,11,13")
    for p in [2, 3, 5, 7, 11, 13]:
        total = 0
        count_contain = 0
        counts = {"case2": 0, "case3_nonalt": 0, "alt": 0,
                  "case1_rank4": 0, "case1_bad": 0}
        for c in product(range(p), repeat=5):
            if all(x == 0 for x in c) or next(x for x in c if x) != 1:
                continue
            total += 1
            c1, c2, c3, c4, c5 = c
            c6 = -(c1 + c2 + c3 + c4 + c5)
            X = (c1 + c3 + c4) % p
            Y = (c4 + c5 + c6) % p
            Z = (c1 + c2 + c5) % p
            Q = (c1*c2 + c1*c3 + c1*c4 + c1*c5 + c2*c2 + c2*c3 + c2*c4 +
                 c2*c5 + c3*c3 + c3*c4 + c3*c5 + c4*c5) % p
            alt = all((c[i] - [1, -1, -1, 1, 1][i]) % p == 0 for i in range(5))
            basis = rref(Cmat(c, p), p)
            rank = len(basis)
            u1 = [-1, 1, 0, 0]
            u2 = [0, 0, -1, 1]
            i1 = in_span(u1, basis, p)
            i2 = in_span(u2, basis, p)
            standard = bool(i1 and i2)
            if p != 2:
                pred = (Q != 0) or (X == Y == Z and not alt)
                assert standard == pred, (p, c, standard, pred, rank)
                assert (rank < 4) == (Q == 0), (p, c, rank, Q)
                if alt:
                    assert rank == 1 and not standard
                    counts["alt"] += 1
                elif X == 0 and Y == 0 and Z == 0:
                    assert rank == 2 and standard
                    counts["case2"] += 1
                elif X == Y == Z:
                    assert rank == 3 and standard
                    counts["case3_nonalt"] += 1
                elif rank == 4:
                    assert Q != 0 and standard
                    counts["case1_rank4"] += 1
                else:
                    assert rank == 3 and Q == 0 and not standard
                    counts["case1_bad"] += 1
            if standard:
                count_contain += 1
        if p == 2:
            assert total == 31 and count_contain == 0
            print(f"p=2: forms={total}, V_f subset Std_f never (all fail: {count_contain} contained)")
        else:
            assert total == p**4 + p**3 + p**2 + p + 1
            assert counts["case2"] == p + 1
            assert counts["case3_nonalt"] == p*p - 1
            assert counts["alt"] == 1
            assert counts["case1_rank4"] == p*p*(p*p - 1)
            assert counts["case1_bad"] == p*p*(p + 1)
            print(f"p={p}: forms={total}, contained={count_contain}, "
                  f"case2={counts['case2']}, case3_nonalt={counts['case3_nonalt']}, "
                  f"alt={counts['alt']}, case1_rank4={counts['case1_rank4']}, "
                  f"case1_bad={counts['case1_bad']}")
    print("ALL T2 PRIME-FIELD CRITERION CHECKS PASSED")

if __name__ == "__main__":
    main()
