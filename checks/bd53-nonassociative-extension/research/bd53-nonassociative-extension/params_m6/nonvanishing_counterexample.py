#!/usr/bin/env python3
"""
Exact counterexample over F_3, n=3 showing that when char(F) divides n the
'moreover' nonvanishing condition in Corollary 9.20 / Theorem 9.17 is NOT
implied by alpha1 != alpha2 / lambda != 0 alone.

F_3, n=3:
  A = E12 + E23,  B = E21 - E32,  so [A,B] = I (verified exactly).
  delta: sl_3(F_3) -> F_3 linear with delta(I) = 1.
  Define  x * y = x y + delta([x,y]) I .
Then:
  (1) * is third power-associative and Lie-admissible (checked exactly on
      basis / all elements);
  (2) alpha1=1, alpha2=0 gives alpha1-alpha2 = 1 != 0, yet
      (alpha1-alpha2) z + 2 delta(z) I = z + 2 delta(z) I vanishes at z=I:
      1 + 2*1 = 0 in F_3, so the nonvanishing condition fails;
  (3) A*B = B*A but AB != BA, so the iff hypothesis (i) fails.
"""
p = 3
n = 3

def zero(): return [[0]*n for _ in range(n)]
def eye(): return [[1 if i == j else 0 for j in range(n)] for i in range(n)]
def E(i, j):
    M = zero(); M[i][j] = 1; return M
def add(A, B): return [[(A[i][j]+B[i][j]) % p for j in range(n)] for i in range(n)]
def sub(A, B): return [[(A[i][j]-B[i][j]) % p for j in range(n)] for i in range(n)]
def scale(c, A): return [[(c*A[i][j]) % p for j in range(n)] for i in range(n)]
def mul(A, B): return [[sum(A[i][k]*B[k][j] for k in range(n)) % p for j in range(n)] for i in range(n)]
def comm(A, B): return sub(mul(A, B), mul(B, A))
def tr(A): return sum(A[i][i] for i in range(n)) % p
def flat(A): return tuple(A[i][j] for i in range(n) for j in range(n))
def unflat(v): return [[v[i*n+j] for j in range(n)] for i in range(n)]

I = eye()
B0 = [E(i, j) for i in range(n) for j in range(n)]  # basis, index i*n+j

# ---- commutator pair with [A,B] = I ----
A = add(E(0, 1), E(1, 2))
B = add(E(1, 0), scale(2, E(2, 1)))   # E21 - E32
assert comm(A, B) == I, "commutator certificate failed"
print("CHECK [A,B] = I:", True)
print("A =", A)
print("B =", B)

# ---- delta on sl_3: delta(E11-E33)=1, delta(E22-E33)=0, offdiagonal 0 ----
# basis of sl_3: E_ij (i!=j), E11-E33, E22-E33.
# Express any trace-zero C: coefficients of offdiagonal are C_ij; diagonal coeffs:
# C = sum_{i!=j} C_ij E_ij + C_00 (E00-E22) + C_11 (E11-E22)  (char 3: since C_22=-C_00-C_11)
def delta(C):
    assert tr(C) == 0
    return C[0][0] % p   # coefficient of E00-E22; delta(I)=delta(E00+E11+E22)=E00 coeff =1
assert delta(I) == 1
print("CHECK delta(I) = 1:", True)

# ---- product * ----
def star(X, Y):
    return add(mul(X, Y), scale(delta(comm(X, Y)), I))

# bilinear extension: check basis-pair coefficients define it; verify identities.
# (1) third power-associativity: check for all 3^9 elements (exact finite check)
#     plus we also give the formal proof in the report.
def mat_from_coords(c):
    return unflat(c)

all_x_checked = True
for num in range(p ** (n*n)):
    t = num
    c = []
    for _ in range(n*n):
        c.append(t % p); t //= p
    X = mat_from_coords(c)
    lhs = star(star(X, X), X)
    rhs = star(X, star(X, X))
    if lhs != rhs:
        all_x_checked = False
        break
print("CHECK third power-associative on all 3^9=19683 matrices:", all_x_checked)
assert all_x_checked

# (2) Lie-admissibility: {x,y} = star(x,y)-star(y,x) must satisfy Jacobi.
# It is trilinear, so check the 9^3=729 basis triples exactly.
def brace(X, Y): return sub(star(X, Y), star(Y, X))
jac_ok = True
for i in range(n*n):
    for j in range(n*n):
        for k in range(n*n):
            X, Y, Z = B0[i], B0[j], B0[k]
            val = add(add(brace(brace(X, Y), Z), brace(brace(Z, X), Y)),
                      brace(brace(Y, Z), X))
            if val != zero():
                jac_ok = False
                break
        if not jac_ok: break
    if not jac_ok: break
print("CHECK Jacobi on all basis triples (hence Lie-admissible):", jac_ok)
assert jac_ok

# (3) failure of zLpd iff and of the nonvanishing condition
lhs = star(A, B); rhs = star(B, A)
print("CHECK A*B = B*A:", lhs == rhs)
print("CHECK AB != BA:", mul(A, B) != mul(B, A))
print("CHECK {A,B} =", flat(brace(A, B)))
# alpha1-alpha2 = 1; z=I: (alpha1-alpha2)I + 2 delta(I) I = I+2I = 0
z = I
val = add(scale(1, z), scale(2 * delta(z), I))
print("CHECK z=I gives (alpha1-alpha2)z + 2 delta(z) I =", flat(val), "(zero in F_3)")
assert lhs == rhs and mul(A, B) != mul(B, A)
assert all(v % p == 0 for v in flat(brace(A, B)))
assert all(v % p == 0 for v in flat(val))
print("ALL CERTIFICATES PASSED")
