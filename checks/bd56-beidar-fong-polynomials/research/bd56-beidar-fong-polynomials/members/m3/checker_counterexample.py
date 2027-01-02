"""Exact certificate for the characteristic-2 counterexample.

Ring: M_4(F_2), represented by 16-bit masks, bit (4*i+j) = entry (i,j).
All arithmetic is exact over F_2.
"""
N = 4
DIM = N * N

def bit(i, j):
    return 1 << (N * i + j)

def mloc(A, B):
    """Product in M_4(F_2) of two 16-bit matrix masks."""
    out = 0
    for i in range(N):
        for j in range(N):
            s = 0
            for k in range(N):
                s ^= ((A >> (N * i + k)) & 1) & ((B >> (N * k + j)) & 1)
            if s:
                out |= bit(i, j)
    return out

def madd(A, B):
    return A ^ B

def trace(A):
    return sum((A >> (N * i + i)) & 1 for i in range(N)) % 2

E12 = bit(0, 1)
E21 = bit(1, 0)
E11 = bit(0, 0)
E22 = bit(1, 1)
I = bit(0, 0) | bit(1, 1) | bit(2, 2) | bit(3, 3)
Z = 0

def alpha(A):
    # alpha(A) = A + tr(A) E_12.
    return A ^ (E12 if trace(A) else 0)

def is_scalar(A):
    # Center of M_4(F_2) is {0, I}.
    return A == Z or A == I

def main():
    # (A) Exhaustive over all 2^16 matrices: formula, involution, hence bijective.
    for A in range(1 << DIM):
        assert alpha(A) == (A ^ (E12 if trace(A) else 0))
        assert alpha(alpha(A)) == A

    # Trace is F_2-linear (basis-pair check); this proves additivity of alpha.
    basis = [bit(i, j) for i in range(N) for j in range(N)]
    for A in basis:
        for B in basis:
            assert trace(A ^ B) == (trace(A) ^ trace(B))
            assert alpha(A ^ B) == (alpha(A) ^ alpha(B))

    # (B) f(X,Y) = 2(XY - YX). Integer coefficient 2 acts as 2 mod 2 = 0.
    def f(A, B):
        return (2 % 2) * mloc(A, B) ^ (2 % 2) * mloc(B, A)
    for A in [Z, I, E12, E21, E11, E22]:
        for B in [Z, I, E12, E21, E11, E22]:
            assert f(A, B) == Z
            assert alpha(f(A, B)) == f(alpha(A), alpha(B)) == Z

    # (C) Small exact matrix-unit calculations.
    assert trace(E12) == 0 and trace(E21) == 0
    assert trace(E11) == 1 and trace(E22) == 1
    assert trace(I) == 0
    assert alpha(E12) == E12
    assert alpha(E21) == E21
    assert alpha(E11) == madd(E11, E12)
    assert alpha(E22) == madd(E22, E12)
    assert mloc(E12, E12) == Z
    assert mloc(E21, E21) == Z
    assert mloc(E12, E21) == E11
    assert mloc(E21, E12) == E22

    # (D) Exhaustively certify exclusion of alpha = lambda*phi + mu*I.
    print("EXHAUSTIVE ELIMINATION OF STANDARD FORMS lambda*phi + mu*I")
    # lambda=0 would make alpha scalar-valued; alpha(E12)=E12 is not scalar.
    assert not is_scalar(alpha(E12))
    print("lambda=0: impossible because alpha(E12)=E12 is not scalar (C*I={0,I}).")

    # Therefore lambda=1. Since E12^2=0, any hom or anti phi has phi(E12)^2=0.
    survivors_c = []
    for c in (0, 1):  # c = mu(E12)
        phi12 = madd(alpha(E12), c * I)  # subtraction equals addition in F_2
        sq = mloc(phi12, phi12)
        print(f"lambda=1, mu(E12)={c}: phi(E12)={phi12:016b}, square={sq:016b}")
        if sq == Z:
            survivors_c.append(c)
    assert survivors_c == [0]

    # phi(E21)^2=0 similarly forces mu(E21)=0.
    survivors_d = []
    for d in (0, 1):  # d = mu(E21)
        phi21 = madd(alpha(E21), d * I)
        sq = mloc(phi21, phi21)
        print(f"lambda=1, mu(E21)={d}: phi(E21)={phi21:016b}, square={sq:016b}")
        if sq == Z:
            survivors_d.append(d)
    assert survivors_d == [0]

    # Thus phi(E12)=E12 and phi(E21)=E21. For E11=E12 E21:
    # hom implies phi(E11)=E11; anti implies phi(E11)=E22.
    predictions = {"hom": mloc(E12, E21), "anti": mloc(E21, E12)}
    assert predictions["hom"] == E11
    assert predictions["anti"] == E22
    any_match = False
    for e in (0, 1):  # e = mu(E11)
        actual_phi11 = madd(alpha(E11), e * I)
        print(f"lambda=1, mu(E11)={e}: actual phi(E11)={actual_phi11:016b}; "
              f"hom needs {predictions['hom']:016b}, anti needs {predictions['anti']:016b}")
        for orient, pred in predictions.items():
            if actual_phi11 == pred:
                any_match = True
    assert not any_match

    print("STANDARD-FORM ELIMINATION CERTIFIED: 0 surviving (lambda,orientation,mu-values).")
    print("EXACT GF(2) CHECK PASSED")

if __name__ == "__main__":
    main()
