"""Independent check of the R-26 witness over F_3 (pure Python, no imports).

B is the exterior algebra on x, y over F_3 with basis (1, x, y, z = xy):
x*y = z, y*x = -z, and all other products of positive-degree elements are 0.
A = M_2(B) has the 16-element basis E_{ij} * b.
delta is the reduction mod 3 of the integer formula of the R-26 report.
The script prints its measurements and ends with ALL INDEPENDENT CHECKS PASSED.
"""
import itertools

P = 3
BN = 4  # 0=1, 1=x, 2=y, 3=z
MUL = [[{} for _ in range(BN)] for _ in range(BN)]
for i in range(BN):
    MUL[0][i] = {i: 1}
    MUL[i][0] = {i: 1}
MUL[1][2] = {3: 1}       # x*y = z
MUL[2][1] = {3: P - 1}   # y*x = -z


def badd(u, v):
    out = dict(u)
    for k, c in v.items():
        out[k] = (out.get(k, 0) + c) % P
    return {k: c for k, c in out.items() if c}


def bmul(u, v):
    out = {}
    for i, ci in u.items():
        for j, cj in v.items():
            for k, ck in MUL[i][j].items():
                out[k] = (out.get(k, 0) + ci * cj * ck) % P
    return {k: c for k, c in out.items() if c}


def idx(i, j, b):
    return (i * 2 + j) * 4 + b


def a_add(u, v):
    return [(x + y) % P for x, y in zip(u, v)]


def a_scale(u, a):
    return [(x * (a % P)) % P for x in u]


def a_neg(u):
    return [(-x) % P for x in u]


def a_mul(u, v):
    out = [0] * 16
    for i in range(2):
        for j in range(2):
            for k in range(2):
                left = {b: u[idx(i, j, b)] for b in range(BN) if u[idx(i, j, b)]}
                right = {b: v[idx(j, k, b)] for b in range(BN) if v[idx(j, k, b)]}
                for b, c in bmul(left, right).items():
                    out[idx(i, k, b)] = (out[idx(i, k, b)] + c) % P
    return out


def a_comm(u, v):
    return a_add(a_mul(u, v), a_neg(a_mul(v, u)))


def basis():
    out = []
    for t in range(16):
        v = [0] * 16
        v[t] = 1
        out.append(v)
    return out


E = basis()


def delta_vec(M):
    def entry(i, j):
        return {b: M[idx(i, j, b)] for b in range(BN) if M[idx(i, j, b)]}

    def coef(u, k):
        return u.get(k, 0)

    a, b, c, d = entry(0, 0), entry(0, 1), entry(1, 0), entry(1, 1)
    tl = badd(badd({1: (-(coef(a, 1) + coef(d, 1))) % P},
                   {2: (-coef(d, 2)) % P}), {3: coef(d, 3) % P})
    tr = badd(badd({0: (-coef(b, 0)) % P}, {1: (-coef(b, 1)) % P}),
              {3: (-2 * coef(b, 3)) % P})
    bl = badd(badd({0: coef(c, 0) % P}, {1: coef(c, 1) % P}),
              {2: (2 * coef(c, 2)) % P})
    br = badd(badd({1: (-(coef(a, 1) + coef(d, 1))) % P},
                   {2: (-coef(a, 2)) % P}), {3: coef(a, 3) % P})
    out = [0] * 16
    for bi, val in ((0, tl), (1, tr), (2, bl), (3, br)):
        i, j = divmod(bi, 2)
        for k, cc in val.items():
            out[idx(i, j, k)] = cc % P
    return out


D = [delta_vec(v) for v in E]


def apply_delta(u):
    out = [0] * 16
    for t in range(16):
        if u[t]:
            out = a_add(out, a_scale(D[t], u[t]))
    return out


bad = 0
for x in E:
    for y in E:
        xy = a_comm(x, y)
        for z in E:
            lhs = apply_delta(a_comm(xy, z))
            rhs = a_add(a_add(a_comm(a_comm(apply_delta(x), y), z),
                              a_comm(a_comm(x, apply_delta(y)), z)),
                        a_comm(xy, apply_delta(z)))
            if lhs != rhs:
                bad += 1
print("LTD identity failures over 16^3 basis triples:", bad)
assert bad == 0, "delta is not a Lie triple derivation"


def rank(rows):
    rows = [r[:] for r in rows]
    n = len(rows[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % P:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], P - 2, P)
        rows[r] = [(v * inv) % P for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % P:
                f = rows[i][c]
                rows[i] = [(a - f * b) % P for a, b in zip(rows[i], rows[r])]
        r += 1
        if r == len(rows):
            break
    return r


def nullspace(rows, nvars):
    rows = [r[:] for r in rows]
    pivots = []
    r = 0
    for c in range(nvars):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % P:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], P - 2, P)
        rows[r] = [(v * inv) % P for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % P:
                f = rows[i][c]
                rows[i] = [(a - f * b) % P for a, b in zip(rows[i], rows[r])]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    free = [c for c in range(nvars) if c not in pivots]
    out = []
    for f in free:
        v = [0] * nvars
        v[f] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-rows[i][f]) % P
        out.append(v)
    return out


# Derivations: unknowns d(e_u)[c] at u*16 + c, constraints d(xy)=d(x)y+x d(y).
rows = []
for s in range(16):
    for t in range(16):
        es, et = E[s], E[t]
        est = a_mul(es, et)
        for c in range(16):
            row = [0] * 256
            for u in range(16):
                if est[u]:
                    row[u * 16 + c] = (row[u * 16 + c] + est[u]) % P
            for cp in range(16):
                row[s * 16 + cp] = (row[s * 16 + cp] - a_mul(E[cp], et)[c]) % P
                row[t * 16 + cp] = (row[t * 16 + cp] - a_mul(es, E[cp])[c]) % P
            rows.append(row)
dnull = nullspace(rows, 256)
print("dim Der(A) =", len(dnull))
assert len(dnull) == 18

W = [a_comm(a_comm(E[s], E[t]), E[u])
     for s in range(16) for t in range(16) for u in range(16)]
print("dim [[A,A],A] =", rank(W))
assert rank(W) == 13

zrows = []
for t in range(16):
    for c in range(16):
        zrows.append([a_comm(E[u], E[t])[c] for u in range(16)])
zns = nullspace(zrows, 16)
print("dim Z(A) =", len(zns))
assert len(zns) == 2

Wbasis = []
tmp = []
for w in W:
    if rank(tmp + [w]) > len(tmp):
        tmp.append(w)
Wbasis = tmp
cent_vars = 16 * len(zns)
cent_rows = []
for w in Wbasis:
    for coord in range(16):
        row = [0] * cent_vars
        for u in range(16):
            if w[u]:
                for k in range(len(zns)):
                    row[u * len(zns) + k] = (row[u * len(zns) + k]
                                             + w[u] * zns[k][coord]) % P
        cent_rows.append(row)
cns = nullspace(cent_rows, cent_vars)
print("dim Cent(A) =", len(cns))
assert len(cns) == 6
cent_maps = []
for v in cns:
    m = [0] * 256
    for u in range(16):
        for k in range(len(zns)):
            cv = v[u * len(zns) + k]
            if cv:
                for c in range(16):
                    m[u * 16 + c] = (m[u * 16 + c] + cv * zns[k][c]) % P
    cent_maps.append(m)

delta_flat = [D[t][c] for t in range(16) for c in range(16)]
allS = dnull + cent_maps
rS = rank([v[:] for v in allS])
rSd = rank([v[:] for v in allS] + [delta_flat])
print("dim S =", rS, "; rank(S + delta) =", rSd, "; delta in S:", rSd == rS)
assert rS == 24 and rSd == 25

# Direct proof of non-membership: f delta(e11*x) f = -E22*x is not in E22*Z(B).
dex11 = apply_delta(E[idx(0, 0, 1)])
fmat = E[idx(1, 1, 0)]
conj = a_mul(a_mul(fmat, dex11), fmat)
target = [0] * 16
target[idx(1, 1, 1)] = P - 1
assert conj == target
zb = [E[idx(1, 1, 0)], E[idx(1, 1, 3)]]
assert rank([v[:] for v in zb] + [target]) > rank([v[:] for v in zb])
print("f delta(E11*x) f == -E22*x and E22*x outside E22*Z(B): True")
print("x not central in B:", MUL[1][2] != MUL[2][1])
assert MUL[1][2] != MUL[2][1]
print("ALL INDEPENDENT CHECKS PASSED")
