Status: PROVED. For a (not necessarily unital) associative ring A, condition
(a) at d=1 holds if and only if A has a two-sided identity (the zero ring
included); hence A satisfies (a) for some d in N if and only if A is unital.
For unital rings, the maximal admissible d can be 1: every nonzero
commutative unital ring and every nonzero upper triangular ring T_n(S)
(n >= 2, S commutative) fail (a) at d=2, and the unital semiprime ring
A = prod_{n>=1} M_n(F) fails (a) for every d >= 2 while satisfying (a) at
d=1. Exact spectra: M_n(Z) over a nonzero commutative unital ring Z has
admissible d = {1,...,n}; a simple unital ring A has admissible d =
{d in N : d^2 <= dim_Z A} (all d if dim_Z A = infinity); the free algebra
F<X1,X2> is d-free, hence satisfies (a), for every d. Complete report:
results/bd44-d-condition-general-ring.md.

# Proof

## 0. Definitions (BCM 2007, pp. 17--20, 33--35; Brešar 2003, pp. 2289--2290)

Let A be an associative ring with centre Z(A). For m >= 1, I,J finite
subsets of {1,...,m}, and arbitrary functions E_i: A^{m-1} -> A (i in I),
F_j: A^{m-1} -> A (j in J), the basic FI (1.12) is

    sum_{i in I} E_i(x_1,...,x_i-hat,...,x_m) x_i
  + sum_{j in J} x_j F_j(x_1,...,x_j-hat,...,x_m) = 0          (1.12)

for all x_1,...,x_m in A. Here A^0 = {0}; a map on A^0 is a constant in A;
empty sums are 0.

A solution of (1.12) is standard (2.12) if there exist functions
p_{ij}: A^{m-2} -> A (i in I, j in J, i != j) and
lambda_k: A^{m-1} -> Z(A) (k in I union J), with lambda_k = 0 if
k not in I cap J, such that

    E_i(x^i) = sum_{j in J, j != i} x_j p_{ij}(x^{ij}) + lambda_i(x^i),
    F_j(x^j) = - sum_{i in I, i != j} p_{ij}(x^{ij}) x_i - lambda_j(x^j).

Condition (a) at d in N: for all m >= 1 and all I,J subset {1,...,m} with
max(|I|,|J|) <= d, (1.12) has only standard solutions.

Here N = {1,2,...} is the set of positive integers (as in BCM line 377).
Define D(A) = {d in N : A satisfies (a) at d}, and ad(A) = max D(A) in
N union {infinity} when D(A) is nonempty. Since (a) at d implies (a) at
every d' < d, D(A) is either empty or of the form {1,...,ad(A)} or all N.

## 1. Theorem 1 (d=1 classification)

Theorem 1. Let A be a ring (possibly the zero ring). Then (a) at d=1 holds
if and only if A has a two-sided identity. Consequently D(A) is nonempty
if and only if A is unital (zero ring included), and then 1 in D(A).

Proof. (=>) Take m=2, I={1}, J={2}, E_1(x_2)=x_2, F_2(x_1)=-x_1.
Then E_1(x_2)x_1 + x_2 F_2(x_1) = x_2 x_1 - x_2 x_1 = 0, so this is a
solution of (1.12) with max(|I|,|J|)=1. By (a) at d=1 it is standard, so
there is p = p_{12}(0) in A with x_2 p = x_2 and p x_1 = x_1 for all
x_1,x_2 in A. Thus p x = x p = x for all x, so p is a two-sided identity.

(<=) Assume A has an identity 1. All shapes with max(|I|,|J|)<=1 (four nonvacuous types plus the vacuous case):
- I=J=empty: trivial.
- I={i}, J=empty: E_i(x^i) x_i = 0 for all x; put x_i=1, so E_i=0,
  the standard solution.
- I=empty, J={j}: same, put x_j=1, so F_j=0.
- I=J={i}: E_i(x^i)x_i + x_i F_i(x^i)=0; put x_i=1, so
  F_i=-E_i; then E_i(x^i) commutes with every x_i, hence takes values in
  Z(A). Thus E_i=lambda_i in Z, F_i=-lambda_i, which is standard.
- I={i}, J={j}, i != j: renumber i=1, j=2. We have
  E_1(x_2,...,x_m)x_1 + x_2 F_2(x_1,x_3,...,x_m)=0. Put x_1=1:
  E_1(x_2,...,x_m) = -x_2 F_2(1,x_3,...,x_m) = x_2 p(x_3,...,x_m)
  with p := -F_2(1,...). Substituting back and putting x_2=1 gives
  p x_1 + F_2(x_1,x_3,...,x_m)=0, so F_2 = -p x_1; this is standard with
  p_{12}=p and lambda_k=0 (since I cap J = empty).
So every FI with max(|I|,|J|)<=1 is standard. QED.

Corollary 1.1. Every nonzero nonunital ring (for example 2Z, or a nonzero
ring with zero multiplication, or the strictly upper triangular matrices
N_3(F)) has D(A) = empty. For A=2Z, the nonstandard solution is the one in
the (=>) direction: standardness would force p in 2Z with 2p=2, i.e.
2(2q)=2, impossible in Z. For F_2 with zero multiplication, the nonzero additive element 1 of F_2
(not a multiplicative identity) as E_1 in the identity E_1 x_1 = 0
(m=1, I={1}, J=empty) is nonstandard because the standard solution is
E_1=0.

This proof reproduces BCM p. 35 and extends the remark of Brešar 2003,
p. 2291 ("a d-free ring must necessarily contain an identity element") to
condition (a) alone.

## 2. Failure at d=2

Theorem 2. (i) If A is a nonzero commutative unital ring, then
E_1(x_2)=-x_2, E_2(x_1)=x_1 (m=2, I={1,2}, J=empty) is a nonstandard
solution of (1.12); hence D(A)={1} and ad(A)=1.
(ii) If S is a nonzero COMMUTATIVE unital ring and n >= 2, then for
A=T_n(S) the function E(X)=e_{1n} X is nonzero and satisfies
E(x_1)x_2 - E(x_2)x_1=0; with E_1(x_2)=-E(x_2), E_2(x_1)=E(x_1)
this is a nonstandard solution of (1.12) with I={1,2}, J=empty. Hence
D(T_n(S))={1} and ad(T_n(S))=1.

Proof. (i) -x_2 x_1 + x_1 x_2 = 0. If the solution were standard, then
because J is empty all E_i would be zero; but E_2(1)=1 != 0.
(ii) For commutative S, every diagonal entry of [x_1,x_2] is a commutator
in S, hence 0, so [x_1,x_2] is strictly upper triangular with row n zero,
and e_{1n}[x_1,x_2]=0. Explicitly
-E(x_2)x_1 + E(x_1)x_2 = e_{1n}(x_1x_2-x_2x_1)=0.
E(e_{nn})=e_{1n} != 0; the standard solution would have E_i=0. QED.
Part (ii) for commutative S is Example 3.33 of Bresar 2023. For
noncommutative S the displayed E fails: with S=M_2(F_2), X=diag(0,E12),
Y=diag(0,E21) in T_2(S) subset M_4(F_2), e_{12}[X,Y]=e_{12} != 0
(checker section D). The noncommutative-S case at d=2 is open. Exact
finite checks for F_2,F_3 scalar fields are in check_bd44.py (section D).

## 3. Matrix rings: failure at d=n+1 from Cayley--Hamilton

Theorem 3. Let F be a field and n >= 1. Then M_n(F) fails condition (a)
at d = n+1. More precisely, there is a nonstandard solution of (1.12) with
J = empty and |I| = r+1 <= n+1.

Proof. Write det(t I_n - x) = t^n + c_1(x)t^{n-1} + ... + c_n(x). Each c_k
is a homogeneous polynomial of degree k in the entries of x, with integer
coefficients (up to sign a sum of principal k x k minors). Fixing the
left-to-right order of the k entry factors of each monomial and assigning
the r-th factor to the r-th variable gives an F-multilinear map
C_k: (M_n(F))^k -> F with C_k(x,...,x) = c_k(x); no division is used.
Identify scalars with scalar matrices. Define U_k(y_1,...,y_k) =
y_1...y_k + sum_{r=1}^{k-1} C_r(y_1,...,y_r) y_{r+1}...y_k + C_k(y_1,...,y_k) I_n,
T_k(x_1,...,x_k) = sum_{sigma in S_k} U_k(x_{sigma(1)},...,x_{sigma(k)}),
and T_0() = I_n. Each T_k is multilinear, and expansion gives the recurrence
   T_k(x_1,...,x_k) = sum_{i=1}^k T_{k-1}(x^i)x_i
                      + (sum_{sigma in S_k} C_k(x_{sigma(1)},...,x_{sigma(k)})) I_n.
Let R = F[t_1,...,t_n] and X = sum t_i x_i in M_n(R). Cayley--Hamilton over
the commutative ring R gives X^n + sum_{k=1}^n c_k(X)X^{n-k}=0. Extracting
the coefficient of t_1...t_n gives T_n(x_1,...,x_n)=0. Hence there is a least
r in {1,...,n} with T_r=0; set k=r-1, so T_k is a nonzero function
(T_0=I_n) and T_{k+1}=0. The recurrence for k+1 gives
   S(x_1,...,x_{k+1}) := sum_{i=1}^{k+1} T_k(x^i)x_i in Z(M_n(F)).
Set m=k+2, I={1,...,m}, J=empty. For 1 <= i <= k+1 define
   E_i(x^i) = -x_m T_k(x_1,...,x_{i-1},x_{i+1},...,x_{k+1}),
and E_m(x_1,...,x_{k+1}) = S(x_1,...,x_{k+1}).
Writing y=x_m, sum_{i=1}^m E_i(x^i)x_i = -y S + S y = 0 because S is
central. So it is a solution of (1.12) with J=empty and m <= n+1.
If it were standard, J=empty and I cap J=empty would force every E_i=0.
But choose u with T_k(u) != 0 (empty tuple if k=0); evaluating E_1 at
x_2=u_1,...,x_{k+1}=u_k and x_m=I_n gives -T_k(u) != 0. So it is
nonstandard, and (a) fails at d=n+1. QED.

For n=2: T_1(x)=x-tr(x)I_2, T_2=0, k=1, m=3,
  S(x_1,x_2)=(tr(x_1x_2)-tr(x_1)tr(x_2))I_2,
  E_1(x_2,x_3)=-x_3(x_2-tr(x_2)I_2),
  E_2(x_1,x_3)=-x_3(x_1-tr(x_1)I_2),
  E_3(x_1,x_2)=S(x_1,x_2).
This is checked exactly on all 64 basis triples over Z, on all 4096 triples
of M_2(F_2), and on all 531441 triples of M_2(F_3); it is trilinear, so the
basis check gives the identity over every field. For n=1 the construction
gives k=0, m=2, E_1(x_2)=-x_2, E_2(x_1)=x_1, i.e. the commutator identity.

## 4. Direct products: lifting failure

Lemma 4 (direct-factor lifting). Let A = B x C be a ring direct product.
If B fails (a) at d, then A fails (a) at d.

Proof. Let (E_i,F_j) be a nonstandard solution of (1.12) on B for some
m, I, J with max(|I|,|J|)<=d. Define on A:
  tilde E_i((b_1,c_1),...,hat,...,(b_m,c_m)) = (E_i(b^i), 0_C),
and similarly tilde F_j = (F_j(b^j),0_C). Then the identity holds in A
coordinatewise (first coordinate is the B identity, second is 0=0).
Suppose it were standard on A, with functions p_{ij}: A^{m-2}->A (for m=1 there are no distinct pairs i,j, so no p_{ij} occur) and
lambda_k: A^{m-1}->Z(A). For any b in B^m set x_r=(b_r,0) in A. Projecting
the standard formula onto the B coordinate gives
  E_i(b^i) = sum_{j in J, j != i} b_j q_{ij}(b^{ij}) + mu_i(b^i),
where q_{ij}(b^{ij}) is the B-coordinate of p_{ij}((b,0)^{ij}) and mu_i(b^i)
is the B-coordinate of lambda_i((b,0)^i). Since lambda_i takes values in
Z(B x C), its B-coordinate lies in Z(B), and mu_k=0 if k not in I cap J.
The same projection of the F_j formula gives a standard representation of
the F_j on B. (For m=1 the p-sums are empty and the same projection applies
to lambda_k, constants in Z(A).) Thus (E_i,F_j) would be standard on B,
a contradiction. The same coordinatewise lift and coordinate projection work for
an arbitrary direct product prod_{lambda in Lambda} B_lambda and a factor
B_{lambda_0}: put the witness value in coordinate lambda_0 and 0 elsewhere.
QED.

Theorem 5. Let F be any field (or let Z be any nonzero commutative unital
ring). Then A = prod_{n>=1} M_n(F) (respectively prod_{n>=1} M_n(Z)) has
D(A) = {1}: it satisfies (a) at d=1, and fails (a) for every d >= 2.

Proof. A is unital, so Theorem 1 gives (a) at 1. Fix d >= 2 and put
n = d-1 >= 1. By Theorem 3 (and its version over any commutative unital
ring, using the same Cayley--Hamilton proof), M_n(F) fails (a) at d=n+1.
Coordinate n is a direct factor of A, so Lemma 4 lifts the nonstandard
solution to A. Hence A fails (a) at d. Since d was arbitrary >= 2, the
claim follows. QED.

## 5. Positive spectra from the literature (audited statements)

- Brešar 2003, Theorem 3.5 (p. 2295): for a commutative unital ring Z and
  n >= 1, for A=M_n(Z) the assertions (i) d-free, (ii) (a), (iii) (a'),
  (iv) (b), (v) (b') are all equivalent to (vi) d <= n. Hence for nonzero Z,
  D(M_n(Z)) = {1,...,n} and ad(A)=n. Exactness at n+1 also follows from
  the proof of Theorem 3 above over Z.
- Brešar 2003, Theorem 3.6 (p. 2295): for a simple unital ring A, the same
  five conditions are equivalent to d^2 <= dim_Z A (infinite dimension
  allowed). Hence D(A) = {d in N : d^2 <= dim_Z A}; in particular every
  infinite-dimensional simple unital ring satisfies (a) for all d, and
  for A=M_m(D) finite-dimensional with dim_Z A = (me)^2 the maximal d is me.
- Brešar 2023, Example 3.33: the displayed certificate E(X)=e_{1n}X
  requires S commutative (the printed text says any unital ring; the
  noncommutative counterexample S=M_2(F_2), X=diag(0,E12), Y=diag(0,E21)
  is in the checker). Recorded as a literature caveat.
- Brešar 2023, Corollary 3.27: simple unital R is d-free iff dim_Z R >= d^2.
  Corollary 3.28: M_d(F) is d-free but not (d+1)-free. Corollary 3.29: the
  free algebra F<X1,X2,...> on at least two indeterminates is d-free for
  every d >= 1 (hence (a) holds for every d). Theorem 3.32: M_d(S) is d-free
  for every unital ring S (hence (a) at d, so ad(M_d(S)) >= d; exact value
  not claimed here). Theorem 3.26: a symmetrically closed prime ring R is a
  d-free ring iff deg(R) >= d (so (a) at all d <= deg(R); all d if deg=∞).
  Theorem 3.23: a prime ring R is a d-free subset of Q_ms(R) iff deg(R)>=d;
  this is a statement with range in Q_ms(R), not in R.
- BCM 2007, Theorem 5.26: if A is semiprime and contains no nonzero ideal
  satisfying St_{2n}, then A is an (n+1)-free subset of Q_ml(A).
- BCM 2007, Lemma 2.9 and Brešar 2003 p. 2290: a nonzero multilinear PI of
  degree m<=d on A gives a nonstandard solution of (1.12) with J=empty and
  |I|<=m, hence failure of (a) at d (proof by writing the PI as
  sum_i f_i(x^i)x_i and choosing a minimum-degree or nonzero-function
  coefficient).

## 6. Exact checks

All exact, deterministic checks are in check_bd44.py; run
  bash research/bd44-d-condition-general-ring/reproduce.sh
which prints and writes results/bd44-d-condition-general-ring-exact-output.txt
ending in ALL BD44 CHECKS PASSED. They cover: the n=2 identity on 64 integer
basis triples, 4096 triples over F_2, 531441 triples over F_3; the direct
factor lift to M_2(F_2) x F_2 on 32768 triples; the d=1 unital check on F_2
over all set-theoretic functions for m<=3 (29 shapes, 101 solutions, all
standard); the zero-multiplication and 2Z nonunital examples; and the
degree-2 commutative and upper-triangular examples over F_2 and F_3.

## 7. Wall additions from the exact audit

The noncommutative upper triangular ring case T_n(S) (n>=2, S noncommutative
unital) at d=2 is open: the displayed certificate E(X)=e_{1n}X fails as
shown by the regression check (S=M_2(F_2), X=diag(0,E12), Y=diag(0,E21)).
