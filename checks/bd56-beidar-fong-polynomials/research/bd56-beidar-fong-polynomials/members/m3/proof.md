# BD-56, direction A: coefficient-exact multilinear Beidar--Fong transfer

All rings are associative.  `[u,v]=uv-vu`.  For a ring `Q`, `C=Z(Q)` is its center.

## 0. The established proper-polynomial theorem used below

Let `f = f(X_1,...,X_m) in Z<X_1,...>` be a multilinear polynomial of degree
`m >= 2`, with integer coefficients `c_pi`, not all zero.  A map
`alpha:M -> Q` is an `f`-homomorphism if it is additive and
`alpha(f(x_1,...,x_m)) = f(alpha(x_1),...,alpha(x_m))` for all `x_i in M`.

We use the following published theorem (the Beidar--Fong theorem in the
`(2m)`-free form).

**Proper BF theorem.**  Assume:

1. one coefficient of `f` is `+1` or `-1`;
2. `M` is a ring, `Q` is a unital ring, and `C=Z(Q)` is a field;
3. `alpha:M -> Q` is additive and is an `f`-homomorphism;
4. the image `M^alpha = {alpha(x): x in M}` is a `(2m)`-free subset of `Q`.

Then there are `lambda in C`, a ring homomorphism or antihomomorphism
`phi:M -> Q`, and an additive map `mu:M -> C` such that

```text
alpha(x) = lambda phi(x) + mu(x)          for every x in M,             (BF)
```

where `mu(x)` is identified with the scalar element `mu(x) 1_Q in Q`.

Sources: M. Bresar, *Functional identities and their applications*,
Bull. Math. Sci. 13 (2023), arXiv:2302.10451, Theorem 4.14; the book
M. Bresar, M. A. Chebotar, W. S. Martindale III, *Functional Identities*,
Birkhauser, 2007, Theorem 6.30; earlier announcement:
M. Bresar, *Functional identities: a survey*,
https://users.fmf.uni-lj.si/bresar/documents/FIsurvey.pdf, Theorem 5.4
(Beidar--Chebotar), with the Beidar--Fong 1999 proper/polynomial case
J. Algebra 217 (1999), 650--667, DOI 10.1006/jabr.1998.7833.

The `(2m)`-free hypothesis is exactly the standard FI threshold used in the
proof: the iterated commutator identity below is a core functional identity
in `2m` variables whose middle functions depend on two variables.  We do not
claim that `2m` is necessary; it is the threshold of the quoted theorem.

For completeness, the identity producing the FI is as follows.  For a
multilinear `f` of degree `m`,

```text
[f(x_1,...,x_m), y]
  = sum_{i=1}^m f(x_1,...,x_{i-1}, [x_i,y], x_{i+1},...,x_m).           (1)
```

Putting `y=f(y_1,...,y_m)` and applying (1) twice gives

```text
[f(x-bar), f(y-bar)]
  = sum_{i,j} f(x_1,...,x_{i-1},
                 f(y_1,...,y_{j-1}, [x_i,y_j], y_{j+1},...,y_m),
                 x_{i+1},...,x_m).                                      (2)
```

Swapping `x` and `y`, using antisymmetry of the outer commutator, adding,
and applying the `f`-homomorphism `alpha` gives the core FI for
`F(x,y)=alpha([x,y])` quoted in the proof of Theorem 4.14 of
arXiv:2302.10451.  The proper BF theorem is the published solution of that
FI and the subsequent recovery of `alpha`.

## 1. Master coefficient-transfer theorem

Let `D = gcd{|c_pi|}` (with `D>0`; it is the positive content of `f`), and
put `f_0 = f/D`, so `f_0` is a primitive integer multilinear polynomial.

**Theorem 1 (gcd-content replacement of the coefficient `1`).**
Keep all assumptions of the proper BF theorem except condition 1, and let
`alpha:M -> Q` be additive and an `f`-homomorphism.  Assume that `M^alpha`
is `(2m)`-free and that `C=Z(Q)` is a field.  Assume that `D` is
cancellable in `Q` (equivalently here: `char(C)=0`, or `char(C)=p>0`
and `p` does not divide `D`).  Then
the conclusion `(BF)` holds for `alpha`.

### Proof

Because `alpha` is additive, it is `Z`-linear: for every integer `n` and
every `x in M`, `alpha(nx)=n alpha(x)`.

**Step 1: normalize the content.**  Write `f=D f_0`.  Since `D` is
cancellable in `Q`, the `f`-homomorphism identity
`alpha(D f_0(x-bar)) = D f_0(alpha(x-bar))`, together with `Z`-linearity of
`alpha`, gives

```text
D alpha(f_0(x-bar)) = D f_0(alpha(x-bar))  ==>  alpha(f_0(x-bar))=f_0(alpha(x-bar)).
```

Thus `alpha` is an `f_0`-homomorphism, and the integer coefficients of
`f_0` have gcd `1`.

**Step 2: symmetrize over variables to obtain a coefficient `1`.**
For `rho in S_m`, define the permuted polynomial
`f_rho(X_1,...,X_m) = f_0(X_{rho(1)},...,X_{rho(m)})`.  Since `f_rho` is
obtained by permuting the input tuple of `f_0`, `alpha` is also an
`f_rho`-homomorphism.  Every integer linear combination of such permuted
polynomials is therefore again preserved by `alpha`.

Let `W_0=X_1X_2...X_m`.  In `f_rho`, the coefficient of `W_0` is the
coefficient of the monomial `X_{rho^{-1}(1)}...X_{rho^{-1}(m)}` in `f_0`.
As `rho` runs through `S_m`, these are precisely all the coefficients
`c_pi` of `f_0` (possibly with repetitions when `f_0` has coincident
coefficients).  Their gcd is `1`, so there are integers `n_rho` such that

```text
sum_{rho in S_m} n_rho [W_0](f_rho) = 1.
```

Put `h = sum_{rho in S_m} n_rho f_rho`.  Then `h` is a nonzero integer
multilinear polynomial of degree `m` whose coefficient of `W_0` is `1`.
Moreover, for every tuple `x-bar in M`, using additivity and `Z`-linearity
of `alpha` and the `f_rho`-homomorphism identities,

```text
alpha(h(x-bar))
  = sum_rho n_rho alpha(f_rho(x-bar))
  = sum_rho n_rho f_rho(alpha(x-bar))
  = h(alpha(x-bar)).
```

Hence `alpha` is an `h`-homomorphism with `h` proper (coefficient `1`).
The proper BF theorem applied to `h` gives `(BF)`.  QED.

### Remark on `K`-linear coefficients

Let `K` be a commutative field embedded centrally in both `M` and `Q`, and
let `f in K<X_1,...,X_m>` be a nonzero multilinear polynomial.  If `alpha`
is `K`-linear (not merely additive), choose a nonzero coefficient `c_pi in K`.
Then `h=c_pi^{-1} f` has coefficient `1`, and `K`-linearity of `alpha`
shows immediately that `alpha` is an `f`-homomorphism iff it is an
`h`-homomorphism.  Thus the proper BF theorem applies to every nonzero
multilinear `f` over a field when `alpha` is `K`-linear.  More generally,
if `K` is a commutative unital ring and some coefficient of `f` is a unit
of `K`, the same rescaling works.

In particular, for integer coefficients, the hypothesis that `char(C)` does
not divide `D` in Theorem 1 is exactly what is needed to avoid the
zero-polynomial collapse in positive characteristic.  It cannot be dropped
for the theorem in the stated `(2m)`-free setting; see Section 3.

## 2. The same transfer for f-derivations and left f-centralizers

The transfer argument only uses that the defining identity for `f` is
`Z`-linear in the values of `f` and that `alpha` (or `delta`, or `phi`) is
`Z`-linear.  Consequently:

**Corollary 2 (conditional transfer for f-derivations).**  Let `f` satisfy
the coefficient condition of Theorem 1 (that is, `D` is cancellable in `Q`)
and let `delta` be an additive `f`-derivation:
`delta(f(x_1,...,x_m)) = sum_i f(x_1,...,x_{i-1},delta(x_i),...,x_m)`.
Cancel `D` as in Step 1 of Theorem 1, then permute variables and take the
integer Bezout combination from Step 2.  Each permuted polynomial is again
a `delta`-derivation identity, and every integer linear combination of them
is also one.  Hence `delta` is an `h`-derivation for a proper multilinear
`h` with coefficient `1`.

Now suppose the proper-polynomial `f`-derivation theorem (book Theorem
6.32, via the freeness theorem used in its proof) applies to this `h`:
in particular `M` is contained in `Q` when that theorem requires it, and
the freeness condition on the domain/graph specified there holds
(Theorem 3.7 uses freeness of the domain/graph; it does **not** follow
merely from `delta(M)` being free).  Because the coefficient transfer
replaces only the
polynomial and leaves `M,Q,delta` unchanged, that domain/graph freeness
hypothesis is unchanged, so the proper theorem applies and yields

```text
delta(x) = lambda x + d(x) + mu(x),      (m-1) lambda = 0,
```

with `d` a derivation and `mu:M -> C` additive (central-valued), on the
same domain and under the same hypotheses as Theorem 6.32.  We do not claim
that freeness of `delta(M)` alone suffices.

**Corollary 3 (left f-centralizers, first-sum identity).**  The defining
identity used in the first display of a left `f`-centralizer is linear in
the coefficients:

```text
phi(f(x_1,...,x_m))
  = sum_pi c_pi phi(x_{pi(1)}) x_{pi(2)} ... x_{pi(m)}.                (LC)
```

It is preserved by replacing `f` by any variable permutation (evaluate
`(LC)` at the permuted tuple) and by taking integer linear combinations of
such identities.  Thus the cancellation of `D` and the Bezout
symmetrization used in Theorem 1 replace `f` by a proper multilinear `h`
without changing the validity of `(LC)`.  Any proper-polynomial
Benkovic--Eremita characterization proved under `(LC)` therefore extends
verbatim under the `D`-cancellability condition of Theorem 1.

We make **no** transfer claim for the second display
`phi(f(x_1,...,x_m))=f(phi(x_1),x_2,...,x_m)`.  For a non-symmetric `f`
that display is a different identity and is not invariant under permuting
variables.  For example, on `M_2(Z)`, take `f=X_1X_2` and
`phi(A)=E_12 A`.  Then `(LC)` is `phi(AB)=phi(A)B`, which holds, while after
swapping the two variables the second display would read
`phi(BA)=B phi(A)`; at `A=I`, `B=E_21`, its left side is
`phi(E_21)=E_11`, whereas its right side is `E_21 E_12=E_22`.  Accordingly,
the transfer above applies only to the permutation-invariant first-sum
identity `(LC)` (or to a theorem whose defining identity is verified
separately to be permutation-invariant).

### Exact residual equation for the standard form

Once `(BF)` is known, substituting `alpha(x_i)=lambda phi(x_i)+mu(x_i)1_Q`
back into the `f`-homomorphism identity gives a further, completely explicit
condition on `lambda,phi,mu`.  Put `z_i=phi(x_i)`, `c_i=mu(x_i) in C`, and
let `f^{#}` be `f` itself if `phi` is a homomorphism, and
`f^{op}(X_1,...,X_m)=sum_pi c_pi X_{pi(m)}...X_{pi(1)}` if `phi` is an
antihomomorphism.  For each subset `S subset {1,...,m}`, let `delta_S` be the
tuple with entry `1_Q` in positions `i in S` and entry `z_i` otherwise.
Multilinearity of `f` gives the identity

```text
lambda f^{#}(z_1,...,z_m) + mu(f(x_1,...,x_m))
  = sum_{S subset {1,...,m}}
      lambda^{m-|S|} (prod_{i in S} c_i) f(delta_S).                    (E)
```

For `mu=0`, `(E)` reduces to
`lambda f^{#}(z_1,...,z_m)=lambda^m f(z_1,...,z_m)` for all
`z_i in phi(M)`.  Thus, apart from the universal shape `(BF)`, the scalar
must satisfy `f`-dependent equations (for example `lambda=lambda^2` for
`f=X_1X_2`; for `f=[X_1,X_2]`, `lambda=lambda^2` when `phi` is a
homomorphism and `-lambda=lambda^2` when `phi` is an antihomomorphism).
Equation `(E)` is exact and may be viewed as the sharpest general statement
obtained before making ring-specific assumptions on `phi(M)`.

## 3. Sharpness: failure in characteristic `p` when all coefficients vanish

The following exact finite counterexample shows that the characteristic
condition in Theorem 1 is essential already for the smallest degree `m=2`
and a center field.

**Counterexample 4.**  Let `p=2`, `n=4`, and

```text
M = Q = M_4(F_2),                 C = Z(Q) = F_2,
f(X_1,X_2) = 2(X_1 X_2 - X_2 X_1).
```

Then:

1. `M_4(F_2)` is `4`-free as a subset of itself (because `M_n(S)` is
   `d`-free whenever `n >= d`; here `d=2m=4`; see Corollary 2.22 of the
   book, quoted as Example 10.3 in arXiv:2302.10451);
2. `f` is the zero polynomial function on `M_4(F_2)`, since every integer
   coefficient is divisible by `char(Q)=2`;
3. define

```text
alpha: M_4(F_2) -> M_4(F_2),       alpha(A) = A + tr(A) E_12,
```

where matrices are over `F_2` and `E_12` is the `(1,2)` matrix unit;
4. `alpha` is additive and is an involution, hence a bijection, so
   `M^alpha=M_4(F_2)` is `4`-free;
5. `alpha` is an `f`-homomorphism, because both sides of the defining
   equality are always zero;
6. nevertheless `alpha` has no representation
   `alpha(A)=lambda phi(A)+mu(A)I` with `lambda in F_2`, `phi` a ring
   homomorphism or antihomomorphism of `M_4(F_2)`, and `mu:M_4(F_2)->F_2`
   additive.

### Verification of (4)--(6)

Write `E_ij` for matrix units.  Since `tr(E_12)=tr(E_21)=0` and
`tr(I)=4=0` in `F_2`,

```text
alpha(I)=I,      alpha(E_12)=E_12,      alpha(E_21)=E_21,
alpha(E_11)=E_11+E_12,                  alpha(E_22)=E_22+E_12.       (3)
```

Also `tr(A+tr(A)E_12)=tr(A)+tr(A)tr(E_12)=tr(A)`, so
`alpha(alpha(A))=A`; and trace is additive, so `alpha` is additive.
Thus (4) and (5) hold.

Suppose (6) failed and `alpha=lambda phi+mu I` as stated.  Since
`alpha(E_12)=E_12` is not scalar, `lambda != 0`, hence `lambda=1`.
Also `phi != 0`.  The ring `M_4(F_2)` is simple, so a nonzero
homomorphism or antihomomorphism `phi:M_4(F_2)->M_4(F_2)` is injective;
as the ring is finite, it is surjective.  Put `e=phi(I)`.  Then `e^2=e`
and, for every `A`, in the homomorphic case
`e phi(A)=phi(IA)=phi(A)=phi(AI)=phi(A)e`; in the antihomomorphic case
the same two equalities hold with the two factors reversed.  Hence the
image of `phi` is contained in `e M_4(F_2) e`.  Surjectivity forces
`e M_4(F_2)e=M_4(F_2)`, so `e` has rank `4` and `e=I`.  In particular
`phi(I)=I`.

Now `alpha(E_12)=phi(E_12)+mu(E_12)I`, so
`phi(E_12)=E_12+c I` for some `c in F_2`.  Since `E_12^2=0` and homomorphisms
and antihomomorphisms send square-zero elements to square-zero elements,
`(E_12+cI)^2=0`.  In characteristic `2`,
`(E_12+cI)^2=c I`, so `c=0`.  Similarly `phi(E_21)=E_21`.

Finally `E_11=E_12E_21`.  Therefore

```text
phi(E_11)=E_11   if phi is a homomorphism,
phi(E_11)=E_22   if phi is an antihomomorphism.
```

On the other hand, by `(3)`,
`phi(E_11)=alpha(E_11)-mu(E_11)I=(E_11+E_12)+d I` for some `d in F_2`.
If `d=0` this is `E_11+E_12`; if `d=1`, using
`I=E_11+E_22+E_33+E_44` and characteristic `2`, it is
`E_22+E_12+E_33+E_44` (in particular it has a nonzero `E_12` component,
whereas neither `E_11` nor `E_22` does).  Neither value equals `E_11` or
`E_22`.  This contradiction proves (6).

**The same obstruction works in every prime characteristic.**  Let `p` be
any prime and let `m>=2`.  Choose `n=p k >= 2m`, and work in
`M=Q=M_n(F_p)`.  Put `L(A)=tr(A)E_12` and `alpha=I+cL` for any nonzero
`c in F_p` (for example `c=1`).  Since `tr(E_12)=0`, `L^2=0`; hence
`alpha` is additive, invertible (with inverse `I-cL`), and
`M^alpha=M_n(F_p)` is `(2m)`-free because `n>=2m`.  Take
`f=p(X_1X_2-X_2X_1)`; every coefficient vanishes in `F_p`, so `f` is
identically zero and `alpha` is an `f`-homomorphism.

If `alpha=lambda phi+mu I` with `lambda in F_p` and `phi` a ring
homomorphism or antihomomorphism, then `lambda != 0` because
`alpha(E_12)=E_12` is non-scalar.  Thus
`phi(E_12)=lambda^{-1}(E_12-sI)` for some scalar `s`, and
`phi(E_12)^2=0` gives `s^2I+2 lambda^{-1}s E_12=0` (the sign of `s` is
irrelevant in characteristic two), hence `s=0`; similarly
`phi(E_21)=lambda^{-1}E_21`.  Therefore a homomorphism would give
`phi(E_11)=lambda^{-2}E_11`, and an antihomomorphism would give
`phi(E_11)=lambda^{-2}E_22`.  On the other hand,
`alpha(E_11)=E_11+cE_12` forces
`phi(E_11)=lambda^{-1}(E_11+cE_12-tI)`, which has a nonzero `E_12`
component `lambda^{-1}c`; it can equal neither `lambda^{-2}E_11` nor
`lambda^{-2}E_22`.  For `p=2,c=1,n=4` this is exactly the concrete
instance certified below.

The exact checker `checker_counterexample.py` in this directory verifies
the finite-field matrix-unit assertions and exhaustively checks all
`65536` elements of `M_4(F_2)` for `alpha(A)=A+tr(A)E_12` and its
involution property.  It also performs an explicit finite elimination of
all possible standard forms: `lambda in {0,1}`, both orientations
(hom/anti), and all values `mu(E_12),mu(E_21),mu(E_11) in {0,1}`.  It
prints each candidate's square/product test and certifies that zero
candidates survive.  Reproduction command (from this directory):

```bash
python3 checker_counterexample.py
```

Expected final line: `EXACT GF(2) CHECK PASSED`.

## 4. Exact remaining wall for this direction

1. **Non-field center.**  The proper BF theorem assumes `C=Z(Q)` is a field.
   For a central ring with zero divisors or nonunits, quasi-polynomial
   coefficient uniqueness and the final scalar `lambda` need separate
   hypotheses (regularity/cancellability).  The `Z`-coefficient
   symmetrization in Theorem 1 removes the old coefficient-`1` restriction
   completely whenever `D` is cancellable, but it does not make a non-field
   center into a field.
2. **Failure when `char(C)` divides `D`.**  Theorem 1 stops when the content
   of `f` vanishes in `Q`; Counterexample 4 shows that this is not merely a
   defect of the proof in the `(2m)`-free center-field setting.  What extra
   assumptions (for example surjectivity/torsion-freeness of `alpha`, or
   nonvanishing of the induced polynomial on `M`) might rescue individual
   cases is not classified here.
3. **Sharpness of `2m`.**  The method proves the theorem at `(2m)`-free,
   but does not show that `(2m-1)`-free is insufficient for a general
   multilinear `f`, nor that `2m` cannot be lowered for polynomials with
   special symmetries.  Known special cases (e.g. `f=[X_1,X_2]`, where the
   Lie-map theorem needs `3`-freeness) are stronger than the general `(2m)`
   bound, so `(2m)` should be read as the general Beidar--Fong threshold,
   not as an exact sharp constant for every `f`.
4. **F-specific restrictions on `lambda` and `mu`.**  Theorem 1 gives the
   universal shape `alpha=lambda phi+mu`; substituting it back into the
   `f`-homomorphism identity imposes further equations depending on `f`
   (for instance `lambda=lambda^2` for `f=X_1X_2`, and
   `lambda=lambda^2` or `-lambda=lambda^2` for commutator depending on
   hom/anti).  A uniform exact description of these scalar/central
   constraints for arbitrary `f` is left as a refinement rather than needed
   for the standard form.
5. **Genuinely non-multilinear `f`.**  The core identity (1)--(2) uses
   multilinearity.  Polarization/characteristic walls for arbitrary
   polynomials are separate directions and are not claimed here.
