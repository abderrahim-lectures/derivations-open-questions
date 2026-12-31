"""Check all codimension-1 subalgebras (hyperplanes) of A10 over F2,F3."""
import itertools, json
import numpy as np
from quotients10 import mom_mult, W10, rref, nullspace_basis, has_inf

def restricted_mult(M, B, p):
    """Multiplication table of a subalgebra with basis rows B (r x d)."""
    r = B.shape[0]; d = M.shape[0]
    # choose pivot columns P of B to express products
    P = None
    for cols in itertools.combinations(range(d), r):
        if rref(B[:, cols], p, r).shape[0] == r:
            P = list(cols); break
    assert P is not None
    # inverse of B[:,P]
    Aug = np.hstack([B[:, P].copy(), np.eye(r, dtype=np.int64)])
    for col in range(r):
        nz = np.nonzero(Aug[col:, col])[0]; rr = col + int(nz[0])
        if rr != col: Aug[[col, rr]] = Aug[[rr, col]]
        inv = pow(int(Aug[col, col]), -1, p); Aug[col] = (Aug[col]*inv) % p
        for r2 in range(r):
            if r2 != col and Aug[r2, col] != 0:
                Aug[r2] = (Aug[r2] - int(Aug[r2, col])*Aug[col]) % p
    invP = Aug[:, r:].T
    nm = np.zeros((r, r, r), dtype=np.int64)
    for a in range(r):
        for b in range(r):
            prod = np.zeros(d, dtype=np.int64)
            for i in range(d):
                ai = B[a, i]
                if ai:
                    for j in range(d):
                        bj = B[b, j]
                        if bj:
                            prod = (prod + int(ai)*int(bj)*M[i, j]) % p
            coords = (prod[P] @ invP) % p
            nm[a, b] = coords
    return nm

def main():
    M = mom_mult(W10)
    out = {}
    for p in (2, 3):
        found = 0; subspaces = 0; alg = 0; inf_count = 0
        examples = []
        # nonzero functionals up to scalar: first nonzero coord =1 (or for p=2 all nonzero)
        for tup in itertools.product(range(p), repeat=10):
            first = next((i for i, x in enumerate(tup) if x), None)
            if first is None or tup[first] != 1: continue
            f = np.array(tup, dtype=np.int64)
            subspaces += 1
            B = np.array(nullspace_basis(f.reshape(1, -1), p, 10), dtype=np.int64)
            assert B.shape == (9, 10)
            # check subalgebra: f(xy)=0 for all basis x,y of B
            ok = True
            for a in range(9):
                for b in range(9):
                    prod = np.zeros(10, dtype=np.int64)
                    for i in range(10):
                        if B[a, i]:
                            for j in range(10):
                                if B[b, j]:
                                    prod = (prod + int(B[a, i])*int(B[b, j])*M[i, j]) % p
                    if int(np.dot(f, prod) % p) != 0:
                        ok = False; break
                if not ok: break
            if not ok: continue
            alg += 1
            nm = restricted_mult(M, B, p)
            inf, sp = has_inf(nm, p)
            if inf:
                inf_count += 1
                examples.append({'f': f.tolist()})
        print('p', p, 'hyperplanes', subspaces, 'subalgebras', alg, 'inf', inf_count)
        out[str(p)] = {'hyperplanes': subspaces, 'subalgebras': alg, 'inf': inf_count, 'examples': examples}
    with open('research/bd41-part2/subalgebras10_result.json', 'w') as f:
        json.dump(out, f, indent=1)

if __name__ == '__main__':
    main()
