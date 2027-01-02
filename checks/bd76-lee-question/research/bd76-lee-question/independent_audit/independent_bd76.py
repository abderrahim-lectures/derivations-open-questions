#!/usr/bin/env python3
"""Independent exact BD-76 checks; no imports from the coordinator's checker.

Finite fields are polynomial quotient rings, matrices are flat tuples, and
constraint ranks are computed by modular Gaussian elimination.  All arithmetic
is over F_p (or polynomial arithmetic over F_2); no floats or random choices.
"""
import itertools
import argparse
import time

class GF:
    def __init__(self, p, m=1, mod=None):
        self.p, self.m = p, m
        self.q = p ** m
        self.mod = mod
        if m == 1:
            self.basis = [1]
        elif p == 2:
            self.basis = [1 << i for i in range(m)]
        else:
            raise ValueError("this independent checker uses prime fields for odd p")
        if m > 1 and mod is None:
            raise ValueError("modulus required")
    def add(self, a, b):
        return (a + b) % self.p if self.m == 1 else a ^ b
    def neg(self, a):
        return (-a) % self.p if self.m == 1 else a
    def sub(self, a, b):
        return (a - b) % self.p if self.m == 1 else a ^ b
    def mul(self, a, b):
        if self.m == 1:
            return (a * b) % self.p
        # Polynomial multiplication over F_2, followed by exact reduction.
        aa, bb, out = a, b, 0
        while bb:
            if bb & 1:
                out ^= aa
            bb >>= 1
            aa <<= 1
        degree = self.mod.bit_length() - 1
        while out.bit_length() - 1 >= degree:
            out ^= self.mod << (out.bit_length() - 1 - degree)
        return out
    def coords(self, a):
        if self.m == 1:
            return [a % self.p]
        return [(a >> i) & 1 for i in range(self.m)]
    def coordinate(self, a, i):
        return (a % self.p) if self.m == 1 else ((a >> i) & 1)


def gf2(m=1):
    return GF(2, m, {1: None, 2: 0b111, 3: 0b1011}[m])


class Mats:
    def __init__(self, d, F):
        self.d, self.F = d, F
        self.z = (0,) * (d*d)
        self.I = tuple(1 if i == j else 0 for i in range(d) for j in range(d))
    def unit(self, i, j, a=1):
        v = [0] * (self.d*self.d)
        v[i*self.d+j] = a
        return tuple(v)
    def add(self, A, B):
        return tuple(self.F.add(a, b) for a, b in zip(A, B))
    def sub(self, A, B):
        return tuple(self.F.sub(a, b) for a, b in zip(A, B))
    def scale(self, a, A):
        return tuple(self.F.mul(a, x) for x in A)
    def mul(self, A, B):
        d, F = self.d, self.F
        out = [0] * (d*d)
        for i in range(d):
            for k in range(d):
                a = A[i*d+k]
                if not a:
                    continue
                for j in range(d):
                    b = B[k*d+j]
                    if b:
                        out[i*d+j] = F.add(out[i*d+j], F.mul(a, b))
        return tuple(out)
    def comm(self, A, B):
        return self.sub(self.mul(A, B), self.mul(B, A))
    def ad(self, Y, X, n):
        for _ in range(n):
            Y = self.comm(Y, X)
        return Y
    def trace(self, A):
        t = 0
        for i in range(self.d):
            t = self.F.add(t, A[i*self.d+i])
        return t
    def elements(self, rows):
        d, F = self.d, self.F
        for values in itertools.product(range(F.q), repeat=len(rows)*d):
            A = [0] * (d*d)
            for ii, i in enumerate(rows):
                for j in range(d):
                    A[i*d+j] = values[ii*d+j]
            yield tuple(A)


class Elimination:
    """Online row echelon elimination over the prime field F_p."""
    def __init__(self, n, p):
        self.n, self.p = n, p
        self.rows = {}
    def add(self, row):
        p = self.p
        if p == 2:
            x = row
            while x:
                pivot = x.bit_length() - 1
                if pivot in self.rows:
                    x ^= self.rows[pivot]
                else:
                    self.rows[pivot] = x
                    return
            return
        x = [v % p for v in row]
        for pivot in sorted(self.rows, reverse=True):
            if x[pivot]:
                old = self.rows[pivot]
                factor = x[pivot] * pow(old[pivot], -1, p) % p
                x = [(a - factor*b) % p for a, b in zip(x, old)]
        pivot = next((j for j in range(self.n-1, -1, -1) if x[j]), None)
        if pivot is not None:
            inv = pow(x[pivot], -1, p)
            self.rows[pivot] = [(v*inv) % p for v in x]
    @property
    def rank(self):
        return len(self.rows)
    def nullspace2(self):
        assert self.p == 2
        rows = dict(self.rows)
        # Clear each pivot from all other rows.  Pivot is the highest set bit.
        for p in sorted(rows):
            for q in list(rows):
                if q != p and ((rows[q] >> p) & 1):
                    rows[q] ^= rows[p]
        pivots = set(rows)
        free = [j for j in range(self.n) if j not in pivots]
        answer = []
        for f in free:
            v = 1 << f
            for p, row in rows.items():
                if (row >> f) & 1:
                    v |= 1 << p
            answer.append(v)
        return answer


def span2(vectors):
    e = Elimination(len(max(vectors, default=0)).bit_length() if False else 0, 2)
    # Separate simple highest-bit span, avoiding any dependence on row rank code.
    basis = {}
    for v in vectors:
        x = v
        while x:
            p = x.bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    return basis


def in_span2(v, basis):
    x = v
    while x:
        p = x.bit_length() - 1
        if p not in basis:
            return False
        x ^= basis[p]
    return True


class Census:
    def __init__(self, d, rows, F):
        self.d, self.rows, self.F = d, list(rows), F
        self.M = Mats(d, F)
        self.p, self.m = F.p, F.m
        self.in_basis = [(i, j, c) for i in self.rows for j in range(d)
                         for c in range(self.m)]
        self.out_basis = [(i, j, c) for i in range(d) for j in range(d)
                          for c in range(self.m)]
        self.ni, self.no = len(self.in_basis), len(self.out_basis)
        self.nvars = self.ni * self.no
        self.out_mats = [self.M.unit(i, j, F.basis[c])
                         for i, j, c in self.out_basis]
        self.out_index = {v: k for k, v in enumerate(self.out_basis)}
        self.std = self.make_standard()
        self.std_rank = self.rank_vectors(self.std)
        self.std_span2 = span2(self.std) if self.p == 2 else None
    def vector(self, entries):
        if self.p == 2:
            v = 0
            for (i, o), value in entries.items():
                if value:
                    v |= 1 << (i*self.no+o)
            return v
        v = [0] * self.nvars
        for (i, o), value in entries.items():
            v[i*self.no+o] = value % self.p
        return v
    def make_standard(self):
        F, M = self.F, self.M
        result = []
        # lambda*x, with lambda running through an F_p-basis of C=F_q.
        for lam in F.basis:
            entries = {}
            for ii, (i, j, c) in enumerate(self.in_basis):
                product = F.mul(lam, F.basis[c])
                for l in range(self.m):
                    value = F.coordinate(product, l)
                    if value:
                        oo = self.out_index[(i, j, l)]
                        entries[(ii, oo)] = value
            result.append(self.vector(entries))
        # mu(x)*I, with an arbitrary central value on each input basis vector.
        for ii in range(self.ni):
            for l in range(self.m):
                entries = {}
                for a in range(self.d):
                    oo = self.out_index[(a, a, l)]
                    entries[(ii, oo)] = 1
                result.append(self.vector(entries))
        return result
    def rank_vectors(self, vectors):
        e = Elimination(self.nvars, self.p)
        for v in vectors:
            e.add(v)
        return e.rank
    def constraint_rows(self, X, n):
        """Yield independent raw equations for one X, in coordinate form."""
        F, M = self.F, self.M
        xcoords = []
        for i, j, c in self.in_basis:
            xcoords.append(F.coordinate(X[i*self.d+j], c))
        brackets = [M.ad(Y, X, n) for Y in self.out_mats]
        for r in range(self.d):
            for s in range(self.d):
                for l in range(self.m):
                    if self.p == 2:
                        row = 0
                        for ii, coefficient in enumerate(xcoords):
                            if not coefficient:
                                continue
                            base = ii*self.no
                            for oo, B in enumerate(brackets):
                                if F.coordinate(B[r*self.d+s], l):
                                    row |= 1 << (base+oo)
                        if row:
                            yield row
                    else:
                        row = [0] * self.nvars
                        for ii, coefficient in enumerate(xcoords):
                            if not coefficient:
                                continue
                            base = ii*self.no
                            for oo, B in enumerate(brackets):
                                value = F.coordinate(B[r*self.d+s], l)
                                if value:
                                    row[base+oo] = (row[base+oo] + coefficient*value) % self.p
                        if any(row):
                            yield row
    def run(self, n, early=True):
        e = Elimination(self.nvars, self.p)
        target = self.nvars - self.std_rank
        count = 0
        stopped = False
        for X in self.M.elements(self.rows):
            count += 1
            for row in self.constraint_rows(X, n):
                e.add(row)
            if early and e.rank == target:
                stopped = True
                break
        dim = self.nvars - e.rank
        return {'n': n, 'rank': e.rank, 'dimS': dim, 'dimT': self.std_rank,
                'equal': dim == self.std_rank, 'early': stopped,
                'x_seen': count, 'elim': e}
    def witness2(self, elim):
        assert self.p == 2
        for v in elim.nullspace2():
            if not in_span2(v, self.std_span2):
                images = []
                for ii, (i, j, c) in enumerate(self.in_basis):
                    A = [0] * (self.d*self.d)
                    for oo, (a, b, l) in enumerate(self.out_basis):
                        if (v >> (ii*self.no+oo)) & 1:
                            A[a*self.d+b] = self.F.add(A[a*self.d+b], self.F.basis[l])
                    images.append(((i, j, c), tuple(A)))
                return images
        return None


def print_result(d, rows, F, nmax, early=True):
    c = Census(d, rows, F)
    print(f"d={d} GF({F.q}) rows={list(rows)} nvars={c.nvars} dimT={c.std_rank}")
    for n in range(1, nmax+1):
        t = time.time()
        result = c.run(n, early=early)
        print(f"  n={n} rank={result['rank']} dimS={result['dimS']} "
              f"dimT={result['dimT']} equal={result['equal']} "
              f"early={result['early']} x_seen={result['x_seen']} time={time.time()-t:.3f}s")
        if not result['equal'] and F.p == 2:
            w = c.witness2(result['elim'])
            print(f"    nonstandard_witness={w is not None}")
            if w is not None and d <= 3:
                print(f"    witness={w}")
    return c


def trace_check():
    for F in (gf2(1), gf2(2)):
        M = Mats(2, F)
        elements = list(M.elements([0, 1]))
        ok = True
        for X in elements:
            t = M.trace(X)
            for Y in elements:
                C = M.comm(Y, X)
                for n in range(1, 6):
                    if M.ad(Y, X, n) != M.scale(t**(n-1) if F.m == 1 else pow_poly(F, t, n-1), C):
                        ok = False
                        break
                if not ok: break
            if not ok: break
        print(f"trace formula GF({F.q}) n=1..5: {ok}")
        assert ok


def pow_poly(F, a, n):
    out = 1
    for _ in range(n):
        out = F.mul(out, a)
    return out


def exceptional_witness():
    F = gf2(1); M = Mats(2, F)
    E11, E12, E22 = M.unit(0,0), M.unit(0,1), M.unit(1,1)
    I = M.I
    vals = {M.z: M.z, E11: E11, E12: E22, M.add(E11,E12): I}
    rho = list(M.elements([0]))
    for n in range(1, 7):
        ok = all(M.ad(vals[X], X, n) == M.z for X in rho)
        print(f"exception witness n={n}: {ok}")
    print("exception witness [f(E12),E12] != 0:", M.comm(vals[E12], E12) != M.z)


def semiprime_check():
    # Direct component calculation, plus exhaustive standard-form test on the
    # four F_2-basis elements of rho=M_2(F_2)x0.
    F = gf2(1); M = Mats(2, F)
    mats = list(M.elements([0,1]))
    zero = M.z
    def mul(a,b): return (M.mul(a[0],b[0]), M.mul(a[1],b[1]))
    def comm(a,b): return (M.comm(a[0],b[0]), M.comm(a[1],b[1]))
    def iszero(a): return a[0] == zero and a[1] == zero
    R = [(a,b) for a in mats for b in mats]
    rho = [(a,zero) for a in mats]
    semi = all(iszero(a) or any(not iszero(mul(mul(a,r),a)) for r in R) for a in R)
    right = all(mul(x,r) in rho for x in rho for r in R)
    E12, E21 = M.unit(0,1), M.unit(1,0)
    w = mul(comm((E12,zero),(E21,zero)), (E21,zero))
    def f(x): return (zero, x[0])
    def ad(y,x,n):
        for _ in range(n): y = comm(y,x)
        return y
    engel = all(iszero(ad(f(x),x,n)) for x in rho for n in range(1,6))
    # If f=lambda*x+mu(x), the second component would be A=mu_2(A), a scalar
    # matrix for every A.  Check this directly over all A and all additive mu_2.
    basis = [M.unit(i,j) for i in range(2) for j in range(2)]
    central = [M.scale(c, M.I) for c in range(2)]
    standard = False
    for lam1 in range(2):
      for lam2 in range(2):
        for mu_values in itertools.product(range(4), repeat=4):
          # each mu value is a pair of F_2 scalars
          good = True
          for A in mats:
            # second component: A must equal sum mu_2(B) over A's basis coords
            second = zero
            first = zero
            for idx,B in enumerate(basis):
                coeff = A[idx]
                if not coeff: continue
                c1, c2 = divmod(mu_values[idx], 2)
                first = M.add(first, M.add(M.scale(lam1,B), M.scale(c1,M.I)))
                second = M.add(second, M.scale(c2,M.I))
            if (first,second) != f((A,zero)):
                good = False; break
          if good:
            standard = True; break
        if standard: break
      if standard: break
    print(f"semiprime={semi} right_ideal={right} bracket_nonzero={w == (E21,zero)} "
          f"engel_n1_to_5={engel} standard={standard}")
    assert semi and right and w == (E21,zero) and engel and not standard


def brute_m2f2():
    """Exhaust every additive map for both right ideals of M_2(F_2)."""
    F = gf2(1)
    for rows in ([0], [0,1]):
        c = Census(2, rows, F)
        elements = list(c.M.elements(rows))
        # Evaluate all maps by integer variable vectors; 2^8 or 2^16 only.
        counts = {n: 0 for n in range(1,5)}
        nonstandard = {n: 0 for n in range(1,5)}
        for code in range(1 << c.nvars):
            # Decode f and test all x directly, avoiding the rank code entirely.
            images = []
            for ii in range(c.ni):
                A = [0]*4
                for oo,(a,b,l) in enumerate(c.out_basis):
                    if (code >> (ii*c.no+oo)) & 1:
                        A[a*2+b] ^= 1
                images.append(tuple(A))
            def f(X):
                out = [0]*4
                for ii,(i,j,l) in enumerate(c.in_basis):
                    if X[i*2+j]:
                        out = [a^b for a,b in zip(out,images[ii])]
                return tuple(out)
            for n in counts:
                if all(c.M.ad(f(X),X,n) == c.M.z for X in elements):
                    counts[n] += 1
                    if not in_span2(code, c.std_span2):
                        nonstandard[n] += 1
        print(f"brute M2(F2) rows={rows}: " + ", ".join(
            f"n={n}: |S|={counts[n]}, nonstandard={nonstandard[n]}" for n in counts))
        for n in counts:
            assert counts[n] == 1 << (c.nvars - c.run(n, early=False)['rank'])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['basic','wall','brute','special'])
    args = ap.parse_args()
    if args.mode == 'special':
        trace_check(); exceptional_witness(); semiprime_check(); return
    if args.mode == 'brute':
        brute_m2f2(); return
    if args.mode == 'basic':
        print_result(2,[0],gf2(1),6)
        print_result(2,[0,1],gf2(1),6)
        print_result(2,[0],GF(3),4)
        print_result(2,[0,1],GF(3),4)
        print_result(2,[0],GF(5),4)
        print_result(2,[0,1],GF(5),4)
        print_result(2,[0],gf2(2),4)
        print_result(2,[0,1],gf2(2),4)
        print_result(2,[0],gf2(3),4)
        print_result(2,[0,1],gf2(3),2)
        print_result(3,[0],gf2(1),4)
        print_result(3,[0,1],gf2(1),4)
        print_result(3,[0,1,2],gf2(1),4)
        print_result(4,[0,1],gf2(1),2)
    else:
        print_result(3,[0,1],gf2(1),10)
        print_result(3,[0,1,2],gf2(1),6)
        print_result(4,[0,1],gf2(1),8)
        print_result(4,[0,1,2],gf2(1),5)
        print_result(3,[0,1],GF(3),6)
        print_result(2,[0,1],GF(3),8)

if __name__ == '__main__':
    main()
