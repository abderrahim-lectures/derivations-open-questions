"""Exact certificate for the 10-dimensional monomial algebra whose commutator
[x,y] is outside the linear span of the square-zero elements (over every field).

Basis W = [1, x, y, xx, xy, yx, yy, xyx, yxy, xyxy].
Multiplication = concatenation if the concatenated word lies in W, else 0.
"""
import numpy as np
from finite_algebra import Algebra

W = ["1", "x", "y", "xx", "xy", "yx", "yy", "xyx", "yxy", "xyxy"]
IDX = {w: i for i, w in enumerate(W)}


def build(p):
    d = len(W)
    mult = np.zeros((d, d, d), dtype=np.int64)
    for i, u in enumerate(W):
        for j, v in enumerate(W):
            w = ("1" + v if u == "1" else (u + "1" if v == "1" else u + v))
            # normalise: the unit is '1', in the list; concatenation with '1' handled:
            if u == "1":
                w = v
            elif v == "1":
                w = u
            else:
                w = u + v
            if w in IDX:
                mult[i, j, IDX[w]] = 1
    return Algebra(p, mult, names=W, label=f"A10_monomial(F{p})")


def check_field(p, verbose=True):
    A = build(p)
    d = A.d
    assert d == 10
    # 1. associativity on all basis triples (and hence everywhere by bilinearity)
    for i in range(d):
        for j in range(d):
            for k in range(d):
                left = np.zeros(d, dtype=np.int64)
                right = np.zeros(d, dtype=np.int64)
                for a in range(d):
                    for b in range(d):
                        if A.mult[i, j, a] and A.mult[a, k, b]:
                            left[b] = (left[b] + int(A.mult[i, j, a]) * int(A.mult[a, k, b])) % p
                        if A.mult[j, k, a] and A.mult[i, a, b]:
                            right[b] = (right[b] + int(A.mult[j, k, a]) * int(A.mult[i, a, b])) % p
                assert np.array_equal(left % p, right % p), (i, j, k, left, right)

    # 2. square-zero elements and V = span{xx, yx, yy, xyx, yxy, xyxy}
    Smask = A.square_zero_elements() if hasattr(A, "square_zero_elements") else None
    S = A.square_zero_elements()
    X = A.digits_all()
    # V indices: coordinates on {1,x,y,xy} (indices 0,1,2,4) are zero
    Vmask = np.zeros(A.n, dtype=bool)
    VI = [IDX[w] for w in ["xx", "yx", "yy", "xyx", "yxy", "xyxy"]]
    coeffs = np.array(np.meshgrid(*[range(p)] * 6, indexing="ij")).reshape(6, -1).T
    # meshgrid order may vary; encode by subsetting directly
    import itertools
    vids = []
    for vals in itertools.product(range(p), repeat=6):
        vec = np.zeros(d, dtype=np.int64)
        for idx, v in zip(VI, vals):
            vec[idx] = v
        vids.append(A.encode(vec))
    vids = np.array(vids, dtype=np.int64)
    Vmask[vids] = True
    Sset = set(int(z) for z in S)
    Vset = set(int(z) for z in vids)
    assert Sset == Vset, (p, len(Sset), len(Vset), len(Sset - Vset), len(Vset - Sset))

    # 3. commutator c = xy - yx has coordinate xy equal 1; functional phi = xy-coefficient
    c = np.zeros(d, dtype=np.int64)
    c[IDX["xy"]] = 1
    c[IDX["yx"]] = (-1) % p
    phi = lambda v: int(v[IDX["xy"]]) % p
    assert phi(c) == 1 % p
    assert all(phi(X[z]) == 0 for z in vids)
    c_in_spanS = False  # by the functional certificate

    # 4. exact commutator subspace and commutator set for p = 2, 3 (finite check)
    Cspan = A.commutator_span()
    Cmask = A.commutator_elements()
    nC = int(Cmask.sum())
    cidx = A.encode(c)
    assert Cmask[cidx], "c=[x,y] must be a commutator"
    assert not Vmask[cidx]
    # exact unreachable commutators
    unreach = int(np.sum(Cmask & ~Vmask))
    # dimension of intersection Cspan \cap V via rank
    Cspan_plus_V = np.vstack([Cspan, X[vids]])
    dim_plus = A.rref_basis(Cspan_plus_V).shape[0]
    dim_inter = Cspan.shape[0] + 6 - dim_plus
    if verbose:
        print(f"p={p}: dim A={d}, associative=true, |S|=|V|={len(Sset)} (=p^6), "
              f"dim span(S)=6, dim[A,A]={Cspan.shape[0]}, |C|={nC}, "
              f"dim([A,A] cap spanS)={dim_inter}, unreachable commutators={unreach}, "
              f"c=[x,y] in C={bool(Cmask[cidx])}, c in span(S)={c_in_spanS}")
    return dict(p=p, dim=d, associative=True, nS=len(Sset), nC=nC,
                dim_C=Cspan.shape[0], dim_spanS=6, dim_intersection=dim_inter,
                unreachable=unreach, c_in_C=bool(Cmask[cidx]),
                c_in_spanS=c_in_spanS, reachable_set="span(S)=V (S=V is additive)",
                phi_c=phi(c))


if __name__ == "__main__":
    for p in (2, 3):
        check_field(p)
    print("STRUCTURAL PROOF (all fields): writing z = lambda*1 + l + q + r + s by degree,")
    print("z^2=0 forces lambda=0 (degree 0), l=0 (degree 2: l^2 is nonzero for l!=0),")
    print("and coeff_xy(q)=0 (degree 4: q^2 = coeff_xy(q)^2 * xyxy).")
    print("Hence S = span(xx,yx,yy,xyx,yxy,xyxy) =: V over every field.")
    print("phi = coefficient of xy vanishes on V and phi([x,y])=1, so [x,y] is not in span(S),")
    print("hence not a finite sum of square-zero elements: N(A)=infinity.")
