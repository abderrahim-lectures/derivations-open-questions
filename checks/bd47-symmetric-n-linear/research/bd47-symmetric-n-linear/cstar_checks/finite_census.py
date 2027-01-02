#!/usr/bin/env python3
"""Exact finite-field census for symmetric n-linear forms on A = F_p^r.

All arithmetic is exact over F_p (p prime, p in {2,3,5,7}); no floating point,
no randomness.  For each (p,r,n) we compute:
  M              = # multisets of size n from r coordinates = dim Sym^n((F_p^r)^*)
  dim_orth       = dim of forms vanishing whenever a pair of basis args multiplies to 0
  dim_95         = dim of forms satisfying condition (9.5) for every cut k=1..n-1
  dim_96         = dim of forms satisfying condition (9.6) (last slot orthogonal to all others)
  dim_W          = dim of forms with diagonal P(x)=phi(x,...,x) in span{tau(x^n)}
  dim_96_cap_W   = dim of forms satisfying both (9.6) and P in span{tau(x^n)}
The diagonal condition is tested on functions F_p^r -> F_p by exact Gaussian
elimination (evaluation at all p^r points), which handles small characteristic
reductions x^p = x correctly.
"""
import itertools, math, sys


def rank_mod(rows, p):
    """rank of a list of rows (lists) over F_p, exact Gaussian elimination."""
    A = [[x % p for x in row] for row in rows if any(x % p for x in row)]
    if not A:
        return 0
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def nullspace_mod(A_in, ncols, p):
    """basis of {z in F_p^ncols : A_in z = 0}, as list of length-ncols vectors."""
    A = [[x % p for x in row] for row in A_in if any(x % p for x in row)]
    m = len(A)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        z = [0] * ncols
        z[f] = 1
        for i, pc in enumerate(pivots):
            z[pc] = (-A[i][f]) % p
        basis.append(z)
    return basis


def compositions(n, r):
    """all tuples m of length r of nonnegative ints summing to n."""
    if r == 1:
        yield (n,)
        return
    for first in range(n + 1):
        for rest in compositions(n - first, r - 1):
            yield (first,) + rest


def multinomial_mod(m, p):
    n = sum(m)
    v = math.factorial(n)
    for x in m:
        v //= math.factorial(x)
    return v % p


def analyse(p, r, n):
    comps = list(compositions(n, r))
    idx = {m: i for i, m in enumerate(comps)}
    M = len(comps)

    def unit_row(tup):
        m = [0] * r
        for a in tup:
            m[a] += 1
        row = [0] * M
        row[idx[tuple(m)]] = 1
        return row

    orth_rows, c95_rows, c96_rows = [], [], []
    for tup in itertools.product(range(r), repeat=n):
        # orthosymmetry: some pair of basis vectors has product 0 (distinct values)
        if len(set(tup)) >= 2:
            orth_rows.append(unit_row(tup))
        # (9.5): for some cut k, all cross pairs are distinct values (cross product 0)
        splittable = False
        for k in range(1, n):
            if all(tup[i] != tup[j] for i in range(k) for j in range(k, n)):
                splittable = True
                break
        if splittable:
            c95_rows.append(unit_row(tup))
        # (9.6): last slot orthogonal to all previous slots
        if all(tup[i] != tup[n - 1] for i in range(n - 1)):
            c96_rows.append(unit_row(tup))

    # diagonal : F_p^r -> F_p as function; P(x)=sum_m M(m)c_m x^m,
    # condition P in span{x_1^n,...,x_r^n} as functions.
    points = list(itertools.product(range(p), repeat=r))
    N = len(points)
    Eval = []
    Xn = []
    for x in points:
        Eval.append([
            (multinomial_mod(m, p) * math.prod(pow(x[j], m[j], p) for j in range(r))) % p
            for m in comps
        ])
        Xn.append([pow(x[j], n, p) for j in range(r)])
    # left nullspace of Xn (N x r): vectors z length N with sum_t z_t Xn[t][j]=0 all j
    XnT = [[Xn[t][j] for t in range(N)] for j in range(r)]
    z_basis = nullspace_mod(XnT, N, p)
    Wrows = []
    for z in z_basis:
        row = [0] * M
        for t in range(N):
            if z[t]:
                zt = z[t]
                Et = Eval[t]
                for m in range(M):
                    if Et[m]:
                        row[m] = (row[m] + zt * Et[m]) % p
        Wrows.append(row)

    dim_orth = M - rank_mod(orth_rows, p)
    dim_95 = M - rank_mod(c95_rows, p)
    dim_96 = M - rank_mod(c96_rows, p)
    dim_W = M - rank_mod(Wrows, p)
    dim_96_W = M - rank_mod(c96_rows + Wrows, p)
    return dict(p=p, r=r, n=n, M=M, dim_orth=dim_orth, dim_95=dim_95,
                dim_96=dim_96, dim_W=dim_W, dim_96_cap_W=dim_96_W)


def main():
    print("Exact census on A = F_p^r, symmetric n-linear forms")
    print("columns: p r n | M=dim_all | dim_orth | dim_(9.5) | dim_(9.6) | dim_W(P=tau(x^n)) | dim_((9.6) & W) | (9.6)=>W ?")
    print("-" * 120)
    cases = []
    for p in (2, 3, 5):
        for r in (2, 3):
            for n in range(3, 9):
                cases.append((p, r, n))
    for n in range(3, 9):
        cases.append((7, 2, n))
    for (p, r, n) in cases:
        d = analyse(p, r, n)
        ok = (d['dim_96'] == d['dim_96_cap_W'])
        print(f"{p:2d} {r:2d} {n:2d} | {d['M']:3d} | {d['dim_orth']:3d} | {d['dim_95']:3d} | {d['dim_96']:3d} | {d['dim_W']:4d} | {d['dim_96_cap_W']:4d} | {'YES' if ok else 'NO'}")
        # structural sanity checks (theorem predictions)
        assert d['dim_orth'] == d['dim_95']
        if n == 4:
            pass
    print()
    print("Degree-4 detail over F_p^2 (multisets (4,0),(3,1),(2,2),(1,3),(0,4)):")
    for p in (2, 3, 5, 7):
        d = analyse(p, 2, 4)
        print(f"  p={p}: dim_(9.6)={d['dim_96']}, dim_W={d['dim_W']}, dim_((9.6)&W)={d['dim_96_cap_W']}, "
              f"(9.6)=>(9.2) on F_p^2: {'YES' if d['dim_96']==d['dim_96_cap_W'] else 'NO'}, "
              f"multinomial 4!/(2!2!) mod p = {multinomial_mod((2,2),p)}")


if __name__ == "__main__":
    main()
