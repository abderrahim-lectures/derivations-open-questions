# Smallest genuinely exceptional support (size 6) and its proof

Support S = {12304,13204,23014,32014, 04123,40123} (zero-based words).

Pair-graph (42-delta) components:
- C = {12304,13204,23014,32014} (K4)
- D = {04123,40123} (an edge)

Deletion fibers:
- j=0 and j=4: all 4 words of C are singleton fibers; D is one 2-fiber.
  Hence mu_j = lambda_C and (lambda_D-lambda_C)(alpha_04123+alpha_40123)=0.
- j=3: C has pairs {12304,13204},{23014,32014}; D words are singleton fibers.
  Hence mu_3 = lambda_D and
  (lambda_C-lambda_D)(alpha_12304+alpha_13204)=0,
  (lambda_C-lambda_D)(alpha_23014+alpha_32014)=0.
- j=2: same pair partition as j=3, same two conditions.
- j=1: C has pairs {12304,23014},{13204,32014}; D words singleton:
  (lambda_C-lambda_D)(alpha_12304+alpha_23014)=0,
  (lambda_C-lambda_D)(alpha_13204+alpha_32014)=0.

Thus nonproportionality lambda_C != lambda_D can only survive on the linear stratum
  alpha on C = t*(1,-1,-1,1)  (words in order 12304,13204,23014,32014),
  alpha on D = s*(1,-1)       (words 04123,40123),  t,s != 0.
Put
  U = [x1,[x2,x3]x0]x4 = w12304 - w13204 - w23014 + w32014,
  V = [x0,x4]x1x2x3    = w04123 - w40123.
Then f = tU+sV and any pair-relation-compatible nonproportional g is
g = lambda_C t U + lambda_D s V.  For lambda_C != lambda_D, on Z(f),
g = (lambda_D-lambda_C)s V, so g vanishes on Z(f) iff V=0 on Z(f).

Witness over EVERY field F: for rho = s/t in F^*, take
  x0 = E02+E20, x1 = E20+rho*E02, x2 = E01, x3 = E12, x4 = E22.
Then U = -rho*V and V = E02 != 0.  Hence f=0 and g=(lambda_D-lambda_C)s*E02 != 0.
So no nonproportional g works for this support over any field.

Classification size 6: all 6240 closure-failing 6-supports have components
of sizes 4+2 where the 4-component C is one of 810 connected 4-sets with
|Sing(C)|<=2 (15 left-S5 orbits) and the 2-component is a pair in the common
non-neighborhood; 52 orbits under S5, 28 under S5 x reversal.  All 52 S5-orbits
have a 1-dimensional exceptional alpha_C space spanned by (1,-1,-1,1).
