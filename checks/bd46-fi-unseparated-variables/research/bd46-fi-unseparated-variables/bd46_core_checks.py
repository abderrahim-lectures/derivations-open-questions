#!/usr/bin/env python3
"""Exact deterministic checks for the BD-46 report.

All arithmetic is integer arithmetic over prime fields F_p (p = 2, 3, 5).
There is no floating point and no randomness.  The script checks:

1. The finite-algebra part of the bilinear product-FI classification
   (right submodules K_U, orthogonal submodules L_U, dimensions, double
   orthogonality) for small matrix algebras M_k(F_p).
2. Explicit orthogonal-factorization solutions for every subspace in the
   small cases.
3. Exact counts of F_p-linear solution pairs on fields and M_2(F_2),
   compared with the structural rank formula.
4. The central one-term theorem on M_2(F_2): 1350 nonzero central pairs
   built explicitly from GL_2(F_2) and nonzero functionals.
5. The exact finite-domain / zero-divisor checks for f(x)g(y)=0.
6. Exhaustive checks on all additive maps M_2(F_2)->M_2(F_2) of:
   strong commutativity preserving maps, SCP pairs,
   [f(x),x^2]=0 maps, and f(x)^2=x^2 maps.
"""

from itertools import product
from math import prod

def vec_add(u, v, p):
    return tuple((a + b) % p for a, b in zip(u, v))

def span_vectors(vectors, p, N):
    """Return the frozenset of all vectors in the F_p-span of vectors."""
    zero = tuple([0] * N)
    current = {zero}
    for v in vectors:
        v = tuple(x % p for x in v)
        if v in current:
            continue
        new = set(current)
        for s in current:
            for c in range(1, p):
                new.add(tuple((s[j] + c * v[j]) % p for j in range(N)))
        current = new
    return frozenset(current)

def rref_basis(vectors, p, N):
    """A canonical RREF basis of the span of the given vectors."""
    rows = [list(tuple(x % p for x in v)) for v in vectors]
    basis = []
    pivot_cols = []
    for row in rows:
        for b, pc in zip(basis, pivot_cols):
            factor = row[pc] % p
            if factor:
                row = [(row[j] - factor * b[j]) % p for j in range(N)]
        pc = None
        for j in range(N):
            if row[j] % p:
                pc = j
                break
        if pc is None:
            continue
        inv = pow(row[pc], p - 2, p)
        row = [(inv * x) % p for x in row]
        for i, (b, old_pc) in enumerate(zip(basis, pivot_cols)):
            factor = b[pc] % p
            if factor:
                basis[i] = [(b[j] - factor * row[j]) % p for j in range(N)]
        pos = 0
        while pos < len(pivot_cols) and pivot_cols[pos] < pc:
            pos += 1
        basis.insert(pos, row)
        pivot_cols.insert(pos, pc)
    return tuple(tuple(r) for r in basis)

def enumerate_subspaces(p, N):
    """All F_p-subspaces of F_p^N, each as a dict with vector set and basis."""
    all_vectors = list(product(range(p), repeat=N))
    zero = tuple([0] * N)
    seen = {frozenset([zero])}
    queue = [frozenset([zero])]
    head = 0
    while head < len(queue):
        S = queue[head]
        head += 1
        for v in all_vectors:
            if v in S:
                continue
            new = set(S)
            for s in S:
                for c in range(1, p):
                    new.add(tuple((s[j] + c * v[j]) % p for j in range(N)))
            fs = frozenset(new)
            if fs not in seen:
                seen.add(fs)
                queue.append(fs)
    result = []
    for S in queue:
        basis = rref_basis(S, p, N)
        dim = 0
        while p ** dim < len(S):
            dim += 1
        assert p ** dim == len(S)
        result.append({"vectors": S, "basis": basis, "dim": dim})
    result.sort(key=lambda d: (d["dim"], sorted(d["vectors"])))
    return result

def gaussian_binomial(n, k, q):
    if k < 0 or k > n:
        return 0
    num = prod(q ** (n - i) - 1 for i in range(k))
    den = prod(q ** (k - i) - 1 for i in range(k))
    return num // den

def mat_identity(k, p):
    return tuple(1 if i == j else 0 for i in range(k) for j in range(k))

def mat_add(A, B, p):
    return tuple((a + b) % p for a, b in zip(A, B))

def mat_mul(A, B, p, k):
    C = [0] * (k * k)
    for i in range(k):
        for j in range(k):
            s = 0
            for l in range(k):
                s += A[i * k + l] * B[l * k + j]
            C[i * k + j] = s % p
    return tuple(C)

def mat_vec(A, v, p, k):
    out = [0] * k
    for i in range(k):
        s = 0
        for j in range(k):
            s += A[i * k + j] * v[j]
        out[i] = s % p
    return tuple(out)

def all_matrices(k, p):
    return [tuple(x) for x in product(range(p), repeat=k * k)]

def mat_basis(k, p):
    basis = []
    for i in range(k):
        for j in range(k):
            v = [0] * (k * k)
            v[i * k + j] = 1
            basis.append(tuple(v))
    return basis

def flatten_tuple(vecs):
    out = []
    for v in vecs:
        out.extend(v)
    return tuple(out)

def check_bilinear_structure(p, k, n, do_explicit_solutions=True, do_full_orthogonality=True):
    N = k * n
    R_mats = all_matrices(k, p)
    R_basis = mat_basis(k, p)
    R_tuples = [tuple(combo) for combo in product(R_mats, repeat=n)]
    idx = {b: i for i, b in enumerate(R_tuples)}
    V_basis = [tuple(1 if j == i else 0 for j in range(k)) for i in range(k)]
    subspaces = enumerate_subspaces(p, N)
    expected_count = sum(gaussian_binomial(N, d, p) for d in range(N + 1))
    assert len(subspaces) == expected_count, (p, k, n, len(subspaces), expected_count)

    I_b = []
    for b in R_tuples:
        vecs = []
        for v in V_basis:
            blocks = []
            for i in range(n):
                blocks.extend(mat_vec(b[i], v, p, k))
            vecs.append(tuple(blocks))
        I_b.append(span_vectors(vecs, p, N))

    def T_a_of(a, w):
        out = [0] * k
        for i in range(n):
            block = tuple(w[i * k:(i + 1) * k])
            av = mat_vec(a[i], block, p, k)
            for r in range(k):
                out[r] = (out[r] + av[r]) % p
        return tuple(out)

    total_K = 0
    total_L = 0
    for U in subspaces:
        Uset = U["vectors"]
        Ubasis = U["basis"]
        d = U["dim"]
        Kset = frozenset(i for i, Ib in enumerate(I_b) if Ib <= Uset)
        Lset_list = []
        for ia, a in enumerate(R_tuples):
            ok = True
            for u in Ubasis:
                if T_a_of(a, u) != tuple([0] * k):
                    ok = False
                    break
            if ok:
                Lset_list.append(ia)
        Lset = frozenset(Lset_list)
        assert len(Kset) == p ** (k * d), (p, k, n, d, len(Kset))
        assert len(Lset) == p ** (k * (n * k - d)), (p, k, n, d, len(Lset))
        total_K += len(Kset)
        total_L += len(Lset)
        for ib in Kset:
            b = R_tuples[ib]
            for r in R_basis:
                br = tuple(mat_mul(b[i], r, p, k) for i in range(n))
                assert idx[br] in Kset, ("K not right submodule", p, k, n, d)
        for ia in Lset:
            a = R_tuples[ia]
            for r in R_basis:
                ra = tuple(mat_mul(r, a[i], p, k) for i in range(n))
                assert idx[ra] in Lset, ("L not left submodule", p, k, n, d)
        K_basis_coords = rref_basis([flatten_tuple(R_tuples[i]) for i in Kset], p, n * k * k) if Kset else ()
        L_basis_coords = rref_basis([flatten_tuple(R_tuples[i]) for i in Lset], p, n * k * k) if Lset else ()
        assert len(K_basis_coords) == k * d
        assert len(L_basis_coords) == k * (n * k - d)
        def decode_tuple(flat):
            return tuple(tuple(flat[i * k * k:(i + 1) * k * k]) for i in range(n))
        Kbasis = [decode_tuple(flat) for flat in K_basis_coords]
        Lbasis = [decode_tuple(flat) for flat in L_basis_coords]
        for a in Lbasis:
            for b in Kbasis:
                prod_sum = tuple([0] * (k * k))
                for i in range(n):
                    prod_sum = mat_add(prod_sum, mat_mul(a[i], b[i], p, k), p)
                assert prod_sum == tuple([0] * (k * k)), ("not orthogonal", p, k, n, d)
        if do_full_orthogonality:
            perp = []
            for ia, a in enumerate(R_tuples):
                good = True
                for b in Kbasis:
                    prod_sum = tuple([0] * (k * k))
                    for i in range(n):
                        prod_sum = mat_add(prod_sum, mat_mul(a[i], b[i], p, k), p)
                    if prod_sum != tuple([0] * (k * k)):
                        good = False
                        break
                if good:
                    perp.append(ia)
            assert frozenset(perp) == Lset, ("K^perp != L", p, k, n, d)
        if do_explicit_solutions:
            def phi_list(x):
                flat = list(x)
                return [flat[s % len(flat)] for s in range(len(Lbasis))]
            def psi_list(y):
                flat = list(y)
                return [flat[t % len(flat)] for t in range(len(Kbasis))]
            for x in R_mats:
                phis = phi_list(x)
                fx = []
                for i in range(n):
                    acc = tuple([0] * (k * k))
                    for s, alpha in enumerate(Lbasis):
                        if phis[s]:
                            acc = mat_add(acc, tuple((phis[s] * val) % p for val in alpha[i]), p)
                    fx.append(acc)
                for y in R_mats:
                    psis = psi_list(y)
                    gy = []
                    for i in range(n):
                        acc = tuple([0] * (k * k))
                        for t, beta in enumerate(Kbasis):
                            if psis[t]:
                                acc = mat_add(acc, tuple((psis[t] * val) % p for val in beta[i]), p)
                        gy.append(acc)
                    tot = tuple([0] * (k * k))
                    for i in range(n):
                        tot = mat_add(tot, mat_mul(fx[i], gy[i], p, k), p)
                    assert tot == tuple([0] * (k * k)), ("explicit solution failed", p, k, n, d)
    return {"p": p, "k": k, "n": n, "subspaces": len(subspaces),
            "sum_K": total_K, "sum_L": total_L}

def rank_count(q, m, d):
    return prod(q ** m - q ** i for i in range(d))

def count_formula(q, k, n):
    kn = k * n
    k3 = k ** 3
    total = 0
    for d in range(0, min(kn, k3) + 1):
        total += (gaussian_binomial(kn, d, q) * rank_count(q, k3, d)
                  * q ** (k3 * (kn - d)))
    return total

def check_count_brute_field(q, k, n):
    assert k == 1
    targets = list(product(range(q), repeat=n))
    pairs = 0
    for u in targets:
        for v in targets:
            ok = True
            for x in range(q):
                for y in range(q):
                    s = sum((x * u[i]) * (y * v[i]) for i in range(n)) % q
                    if s != 0:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                pairs += 1
    return pairs

def check_count_brute_m2f2():
    p, k, n = 2, 2, 1
    mats = all_matrices(k, p)
    V_basis = [tuple(1 if j == i else 0 for j in range(k)) for i in range(k)]
    total = 0
    for code in range(1 << 16):
        imgs = [mats[(code >> (4 * a)) & 15] for a in range(4)]
        vecs = []
        for A in imgs:
            for e in V_basis:
                vecs.append(mat_vec(A, e, p, k))
        U = span_vectors(vecs, p, k)
        d = 0
        while p ** d < len(U):
            d += 1
        assert p ** d == len(U)
        dim_L = k * (k - d)
        total += p ** (dim_L * (k * k))
    return total

def check_central_m2f2():
    p, k = 2, 2
    mats = all_matrices(k, p)
    idx = {m: i for i, m in enumerate(mats)}
    def det(A):
        return (A[0] * A[3] - A[1] * A[2]) % p
    GL = [A for A in mats if det(A) != 0]
    assert len(GL) == 6
    funcs = []
    for coeff in product(range(p), repeat=4):
        if all(c == 0 for c in coeff):
            continue
        table = []
        for A in mats:
            table.append(sum(coeff[i] * A[i] for i in range(4)) % p)
        funcs.append(tuple(table))
    assert len(funcs) == 15
    def inv2(A):
        return (A[3], A[1], A[2], A[0])
    basis = mat_basis(k, p)
    pairs = set()
    for A in GL:
        Ainv = inv2(A)
        for alpha in funcs:
            imgs_f = []
            for B in basis:
                val = alpha[idx[B]]
                imgs_f.append(tuple((val * x) % p for x in A))
            code_f = tuple(imgs_f)
            for beta in funcs:
                imgs_g = []
                for B in basis:
                    val = beta[idx[B]]
                    imgs_g.append(tuple((val * x) % p for x in Ainv))
                code_g = tuple(imgs_g)
                pairs.add((code_f, code_g))
    assert len(pairs) == 6 * 15 * 15 == 1350
    def eval_map(code, x):
        out = tuple([0] * 4)
        for a, coeff in enumerate(x):
            if coeff:
                img = code[a]
                out = mat_add(out, tuple((coeff * val) % p for val in img), p)
        return out
    def is_scalar(A):
        return A[1] == 0 and A[2] == 0 and A[0] == A[3]
    for code_f, code_g in pairs:
        any_nonzero = False
        for x in mats:
            fx = eval_map(code_f, x)
            for y in mats:
                gy = eval_map(code_g, y)
                prodm = mat_mul(fx, gy, p, k)
                assert is_scalar(prodm)
                if prodm != tuple([0] * 4):
                    any_nonzero = True
        assert any_nonzero
    return len(pairs)

def m2f2_checks():
    def mat(v):
        return ((v >> 0) & 1, (v >> 1) & 1, (v >> 2) & 1, (v >> 3) & 1)
    def vec(M):
        return (M[0] << 0) | (M[1] << 1) | (M[2] << 2) | (M[3] << 3)
    def mul(A, B):
        return (
            ((A[0] * B[0] + A[1] * B[2]) % 2),
            ((A[0] * B[1] + A[1] * B[3]) % 2),
            ((A[2] * B[0] + A[3] * B[2]) % 2),
            ((A[2] * B[1] + A[3] * B[3]) % 2),
        )
    MUL = [[vec(mul(mat(u), mat(v))) for v in range(16)] for u in range(16)]
    COM = [[MUL[u][v] ^ MUL[v][u] for v in range(16)] for u in range(16)]
    SQ = [MUL[u][u] for u in range(16)]
    CB = [[COM[1 << a][1 << b] for b in range(4)] for a in range(4)]
    def apply(code, x):
        out = 0
        for a in range(4):
            if (x >> a) & 1:
                out ^= (code >> (4 * a)) & 15
        return out
    scp_maps = set()
    pair_set = set()
    onto_f = set()
    for fcode in range(1 << 16):
        imgs = [(fcode >> (4 * a)) & 15 for a in range(4)]
        if all(COM[imgs[a]][imgs[b]] == CB[a][b] for a in range(4) for b in range(4)):
            scp_maps.add(fcode)
        gchoices = []
        ok = True
        for b in range(4):
            sols = [gb for gb in range(16)
                    if all(COM[imgs[a]][gb] == CB[a][b] for a in range(4))]
            if not sols:
                ok = False
                break
            gchoices.append(sols)
        if ok:
            for combo in product(*gchoices):
                gcode = sum(combo[a] << (4 * a) for a in range(4))
                pair_set.add((fcode, gcode))
            piv = []
            r = 0
            for v in imgs:
                x = v
                for pv in piv:
                    x = min(x, x ^ pv)
                if x:
                    piv.append(x)
                    piv.sort(reverse=True)
                    r += 1
            if r == 4:
                onto_f.add(fcode)
    std_maps = set()
    for coeff in product(range(2), repeat=4):
        imgs = []
        for a in range(4):
            xi = sum(coeff[t] * (1 if t == a else 0) for t in range(4)) % 2
            val = (1 << a) ^ (9 if xi else 0)
            imgs.append(val)
        std_maps.add(sum(imgs[a] << (4 * a) for a in range(4)))
    assert scp_maps == std_maps, (len(scp_maps), len(std_maps))
    assert len(scp_maps) == 16
    assert len(pair_set) == 256
    std_pairs = set()
    for fcode in std_maps:
        for gcode in std_maps:
            std_pairs.add((fcode, gcode))
    assert pair_set == std_pairs
    assert len(onto_f) == 8
    bracket_maps = set()
    square_maps = set()
    for code in range(1 << 16):
        ok_b = True
        ok_s = True
        for x in range(16):
            fx = apply(code, x)
            if COM[fx][SQ[x]] != 0:
                ok_b = False
            if MUL[fx][fx] != SQ[x]:
                ok_s = False
            if not ok_b and not ok_s:
                break
        if ok_b:
            bracket_maps.add(code)
        if ok_s:
            square_maps.add(code)
    std_bracket = set()
    for lam in (0, 1):
        for coeff in product(range(2), repeat=4):
            imgs = []
            for a in range(4):
                xi = sum(coeff[t] * (1 if t == a else 0) for t in range(4)) % 2
                val = ((1 << a) if lam else 0) ^ (9 if xi else 0)
                imgs.append(val)
            std_bracket.add(sum(imgs[a] << (4 * a) for a in range(4)))
    assert bracket_maps == std_bracket
    assert len(bracket_maps) == 32
    assert len(square_maps) == 1
    ident_code = sum((1 << a) << (4 * a) for a in range(4))
    assert square_maps == {ident_code}
    functions = list(product(range(2), repeat=2))
    sols = 0
    for f in functions:
        for g in functions:
            if all((f[x] * g[y]) % 2 == 0 for x in range(2) for y in range(2)):
                sols += 1
    assert sols == 7
    zd = 0
    evals = 0
    for a in range(16):
        if a == 0:
            continue
        for b in range(16):
            if b == 0 or MUL[a][b] != 0:
                continue
            zd += 1
            for x in range(16):
                for y in range(16):
                    assert MUL[MUL[x][a]][MUL[b][y]] == 0
                    evals += 1
    assert zd == 27 and evals == 27 * 256
    # Noncentrality witnesses in the zero-divisor example of m12:
    # P=E11 (bit code 1), Q=E22 (bit code 8), SWAP=E12+E21 (bit code 6).
    P, Qmat, SWAP = 1, 8, 6
    p_wit = sum(1 for s in range(16) if COM[P][s] != 0)
    q_wit = sum(1 for s in range(16) if COM[Qmat][s] != 0)
    assert p_wit == 12 and q_wit == 12
    assert COM[P][SWAP] != 0 and COM[Qmat][SWAP] != 0
    return {"scp_maps": len(scp_maps), "scp_pairs": len(pair_set),
            "onto_scp": len(onto_f), "bracket_maps": len(bracket_maps),
            "square_maps": len(square_maps), "domain_f2_solutions": sols,
            "zero_divisor_pairs": zd, "zero_divisor_evaluations": evals,
            "P_noncentral_witnesses": p_wit, "Q_noncentral_witnesses": q_wit}

def main():
    print("=== BD-46 exact core checks (integer arithmetic over prime fields) ===")
    for (p, k, n, explicit, orth) in [
        (2, 2, 1, True, True),
        (2, 2, 2, True, True),
        (3, 2, 1, True, True),
        (2, 3, 1, False, False),
    ]:
        info = check_bilinear_structure(p, k, n, do_explicit_solutions=explicit,
                                        do_full_orthogonality=orth)
        print(f"structure M_{k}(F_{p}) n={n}: subspaces={info['subspaces']} "
              f"sum|K_U|={info['sum_K']} sum|L_U|={info['sum_L']} OK")
    for (q, k, n) in [(2, 1, 1), (2, 1, 2), (3, 1, 2)]:
        brute = check_count_brute_field(q, k, n)
        form = count_formula(q, k, n)
        assert brute == form, (q, k, n, brute, form)
        print(f"count q={q} k={k} n={n}: brute={brute} formula={form} OK")
    brute_m2f2 = check_count_brute_m2f2()
    form_m2f2 = count_formula(2, 2, 1)
    assert brute_m2f2 == form_m2f2 == 326146
    print(f"count q=2 k=2 n=1: brute={brute_m2f2} formula={form_m2f2} OK")
    print("count table (F_q-linear solution pairs on M_k(F_q)):")
    for q in (2, 3, 5):
        for (k, n) in [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1)]:
            print(f"  q={q} k={k} n={n}: {count_formula(q, k, n)}")
    nc = check_central_m2f2()
    print(f"central one-term M_2(F_2): nonzero_scalar_pairs={nc} (plus zero pairs 326146 -> 327496) OK")
    res = m2f2_checks()
    for key in ["scp_maps", "scp_pairs", "onto_scp", "bracket_maps",
                "square_maps", "domain_f2_solutions",
                "zero_divisor_pairs", "zero_divisor_evaluations",
                "P_noncentral_witnesses", "Q_noncentral_witnesses"]:
        print(f"{key}={res[key]}")
    print("ALL BD46 CORE CHECKS PASSED")

if __name__ == "__main__":
    main()
