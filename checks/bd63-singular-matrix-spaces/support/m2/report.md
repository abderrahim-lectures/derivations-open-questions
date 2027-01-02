# BD-63: exact results for maximal singular matrix spaces (member m2 / direction d2)

All arithmetic below is exact: integers, rationals, finite fields F_2, F_3.
No floating point and no randomised checks are used.
Reproduce everything with one command: `bash reproduce.sh` (runs in ~5-10 s).
The full transcript is in `exact-output.txt`; the exact n=4 certificate JSON is
`data/n4_classes_report.json`.

Main results obtained here:

1. **n=3, all fields with |F|>=3:** there are exactly **4** left-right
   equivalence classes of maximal singular subspaces of M_3(F):
   the three maximal compression spaces C(0,1), C(1,2), C(2,3) (dims 6,5,6)
   and the 3-dimensional alternating (skew-symmetric in char != 2) space.
   This settles the missing transpose class in the printed list on p. 1262 of
   Bresar--Semrl 1999 (see Section 2).
2. **n=3, F_3:** exhaustive exact classification gives 5811 maximal singular
   subspaces: 13 of type C(0,1), 13 of type C(2,3), 169 of type C(1,2), and
   5616 of alternating type. Thus there are exactly 4 classes over F_3.
3. **n=3, F_2:** exhaustive exact enumeration of all maximal singular
   subspaces gives **1848** spaces in **6** GL_3(F_2) x GL_3(F_2)-orbits:
   the four geometric classes above plus **two genuine F_2-only classes**
   (one of dimension 5 and one of dimension 4). Thus the algebraic-closure
   list is **not** complete over F_2.
4. **n=4 over an algebraically closed field of characteristic 0:** the exact
   list has **10** classes, with explicit bases and exact certificates:
   - the four maximal compression spaces C(0,1), C(1,2), C(2,3), C(3,4)
     (dimensions 12,10,10,12);
   - the four primitive rank-3 classes (12), (13) of Eisenbud--Harris 1988
     and their transposes (all dimension 4);
   - two non-primitive non-compression classes T and T^T of dimension **7**.
   The 4-dimensional space D on p. 151 of Eisenbud--Harris 1988 (the
   "line contained in the Grassmannian" case) is **not maximal singular**:
   it is contained in T (and D^T is contained in T^T). This repairs a subtle
   point in the printed Corollary 1.3 / formula (6) of Eisenbud--Harris.

---

## 1. Conventions and small n

Let F be a field, 0 <= a < b <= n, and
C(a,b) = {T in End(F^n) : T(F^b) subset F^a}
(maximal compression spaces have b=a+1). Two spaces are equivalent if
W = P V Q for P,Q in GL_n(F). We write E_{ij} for the matrix unit
(0-indexed in the scripts, 1-indexed in the displayed matrices below).

- **n=1:** the only singular space is 0, maximal; one class over every field.
- **n=2:** over every field, every maximal singular space is a compression
  space: C(0,1) = {first column zero} and C(1,2) = {last row zero}, two
  classes (both dimension 2). Indeed for a singular pencil A+tB over any
  field, det(A)=det(B)=0 makes det(A+tB)=c t; maximality forces c=0 and a
  singular 2-dim matrix space has rank <=1, hence a common kernel or common
  image. (This is the standard n=2 statement; it is recorded here only for
  completeness and is not used below.)

## 2. n=3 over fields with |F| >= 3

**Theorem 1.** Let F be a field with |F| >= 3. The maximal singular subspaces
of M_3(F) are exactly:
- C(0,1) = {first column zero} (dim 6),
- C(1,2) = {T(F^2) subset F^1}, matrix form
  `[[*,*,*],[0,0,*],[0,0,*]]` (dim 5),
- C(2,3) = {last row zero} = common-image-plane dim 2 (dim 6),
- spaces equivalent to the alternating space
  Alt = {[[0,a,b],[-a,0,c],[-b,-c,0]] : a,b,c in F} (dim 3).
In particular, for algebraically closed F (char != 2, and by the same
argument any |F|>=3) there are exactly **4** classes.

**Proof sketch (all steps exact).**
(a) *Geometric rigidity.* If V subset M_3(F) is singular and |F|>=3, then
det restricted to V is a homogeneous cubic polynomial in d=dim V variables
which vanishes on all F^d. For d=1 it vanishes at t=1 (and is homogeneous),
hence is identically zero. For d>=2, the vanishing ideal of F_q-points of
affine d-space is generated in degree q+1; since 3 < q+1 <= 4 for every
q>=3, a cubic vanishing on F_q^d is the zero polynomial. Thus V is singular
after scalar extension to the algebraic closure.
(b) *Classification over algebraic closure.* Maximal singular subspaces of
M_3 over an algebraically closed field are the three maximal compression
spaces C(0,1), C(1,2), C(2,3) and Alt (dimensions 6,5,6,3). This follows
from Eisenbud--Harris 1988, Theorem 1.1 and 1.2 (primitive rank<=2 space is
3x3 skew-symmetric; rank<=2 compression spaces; maximality gives a=0,1,2);
see also the explicit list in Boralevi et al. 2017, Example 3.1, where the
three displayed matrices are exactly the three compression spaces above.
(c) *Descent to F.* A compression type descends to F because its compression
data is recovered by linear algebra over F: common kernel, common image,
or (for C(1,2)) the 2-space S = {v : dim span{Av:A in V} <= 1} and the line
L = span{Av : A in V, v in S}. For the Alt type: over the algebraic closure
every space equivalent to Alt is of the form H·Alt with H in GL_3, because
Q^T Alt Q = Alt for every Q (congruence preserves skew-symmetry; in char 2
it preserves alternating matrices since v^T S v=0). Suppose V over F is
_geometrically_ Alt-equivalent. The condition H·Alt subset V is a linear
system over F for the 9 entries of H; over the algebraic closure it contains
an invertible solution, and any two invertible solutions differ by an
element of the left stabiliser of Alt, which is exactly the scalars (check
S P^T = P S for all skew S forces P scalar, in every characteristic). If
the F-solution space has dimension 1, any nonzero F-basis is invertible.
If it has dimension D>=2, the determinant restricted to the affine solution
space is a nonzero polynomial of degree 3 in D variables over F; for
|F|=q>=4 it cannot vanish on all F_q^D-points because the vanishing ideal of
affine D-space over F_q is generated in degree q>=4>3 (for infinite F it is
immediate), and the remaining cases F_3 and F_2 are settled by the exact
computations in Section 3 (for F_2 the determinant cubic can vanish on all
F_2-points, which is exactly the source of the two exotic F_2 classes). Hence a nonzero invertible H over F exists and
V = H·Alt is equivalent to Alt over F.

**The missing class in Bresar--Semrl 1999, p.1262.** The text (local file
`sources/BresarSemrl1999.txt`, lines 295-306) says every 3x3 singular space
is contained in Q1 M Q2 with M one of: skew-symmetric; first-column-zero;
`[[*,*,*],[0,0,*],[0,0,*]]`. That is only two compression spaces plus Alt;
the fourth class C(2,3) (last row zero, equivalently common image contained
in a fixed 2-plane, dim 6) is missing. It is the transpose (and hence not
left-right equivalent) of the listed first-column-zero space C(0,1):
C(0,1) has a common kernel line, C(2,3) has zero common kernel and image
span of dimension 2. Our exact F_3 and general-field results confirm that
the correct list has four classes.

## 3. Exact finite-field classifications for n=3

### 3.1 F_3 (and the chart method for q>=3)

Up to equivalence every maximal singular V contains a rank-2 matrix (a
rank<=1 space is contained in a compression space and is not maximal), and
GL_3(F_3)xGL_3(F_3) is transitive on rank-2 matrices. We therefore enumerate
all maximal singular spaces containing A0 = diag(1,1,0).

For |F|>=3, any singular extension B of a singular space containing A0 lies
in the tangent hyperplane W = {B : b_33 = 0} at A0: writing
det(A0+tB)=t c1 + t^2 c2 (because det A0=det B=0) and evaluating at t=1,2
in F_3 gives c1=c2=0, in particular c1=tr(adj(A0)B)=b_33=0.
Inside W we use coordinates
B = [[lam+c11,c12,c13],[c21,lam,c23],[c31,c32,0]],
which is a 7-dimensional complement of span(A0) in W. The script
`scripts/m3_chart_enum.py` enumerates all singular subspaces containing A0
by RREF enumeration over F_3 (5966 spaces, dimensions 1..6), and
`scripts/analyze_chart.py` tests maximality exactly using
det(a+tB)=t tr(adj(a)B)+t^2 tr(adj(B)a) for a,B in M_3(F_3). It finds
exactly **24** maximal subspaces containing A0: 18 of dimension 3, 4 of
dimension 5, 2 of dimension 6.

`scripts/m3_f3_orbits.py` acts with explicit generators of
Stab_G(A0) (G=GL_3(F_3)^2) on these 24 spaces and proves the orbit
partition contains blocks of sizes 18, 4, 1, 1 (four orbits). All 18
dimension-3 spaces are in one orbit; all 4 dimension-5 spaces are in one
orbit; the two dimension-6 spaces are inequivalent (common kernel dimension
1 vs image span dimension 2). By the double-counting formula
  #{spaces in orbit containing A0}
    = (# rank-2 elements of V) * |Stab_G(A0)| / |Stab_G(V)|
with |G|=11232^2=126,157,824 and |Stab_G(A0)|=15552, and the exact rank
element counts 26, 192, 624, 624, one obtains:

| type | dim | chart spaces containing A0 | rank-2 count | |Stab_G(V)| | orbit size (total over F_3) |
|---|---|---|---|---|---|
| Alt | 3 | 18 | 26 | 22464 | 5616 |
| C(1,2) | 5 | 4 | 192 | 746496 | 169 |
| C(0,1) | 6 | 1 | 624 | 9704448 | 13 |
| C(2,3) | 6 | 1 | 624 | 9704448 | 13 |

Total = 5616+169+13+13 = **5811** maximal singular subspaces over F_3.
This is an exact exhaustive certificate; see `exact-output.txt`.

### 3.2 F_2: six classes (two exotic classes)

The C program `scripts/m3_f2_full.c` enumerates **all** subspaces of
M_3(F_2) in RREF with pruning when a partial span contains a nonsingular
matrix, and tests maximality directly in the whole 9-dimensional space by
E(V)={b: b+V subset Sing} == V. It returns **1848** maximal singular spaces:
- dimension 3: 168,
- dimension 4: 1176,
- dimension 5: 490,
- dimension 6: 14.
`scripts/verify_f2.py` independently checks every listed space is valid RREF,
singular, maximal and distinct. `scripts/classify_f2.py` computes the
GL_3(F_2)^2 orbits (|GL_3(F_2)|=168, |G|=28224) and obtains exactly **6**
orbits:

| orbit size | dim | rank distribution of elements | ker dim | image span dim | class |
|---|---|---|---|---|---|
| 1176 | 4 | {0:1, 2:15} | 0 | 3 | **exotic dim 4** |
| 168 | 3 | {0:1, 2:7} | 0 | 3 | Alt (standard alternating space) |
| 441 | 5 | {0:1, 1:5, 2:26} | 0 | 3 | **exotic dim 5** |
| 49 | 5 | {0:1, 1:13, 2:18} | 0 | 3 | C(1,2) compression |
| 7 | 6 | {0:1, 1:21, 2:42} | 0 | 2 | C(2,3) compression (last row zero) |
| 7 | 6 | {0:1, 1:21, 2:42} | 1 | 3 | C(0,1) compression (first column zero) |

The 49-space orbit is exactly the compression family C(1,2) (7 planes x 7
lines flags over F_2). Clean representatives of the two exotic orbits,
written as bases of matrices (RREF output; rows displayed as row strings):

- exotic dim 4 (orbit 1176), basis:
  `[100/000/001], [001/000/010], [000/100/010], [000/010/001]`
  (in exact 0/1 matrix rows: matrices with rows 100,000,001; 001,000,010;
  000,100,010; 000,010,001).
- exotic dim 5 (orbit 441), basis:
  `[100/000/000], [010/000/000], [001/000/010], [000/100/010], [000/010/000]`.

(Exact bit bases are in `data/m3_f2_orbits.json` and `exact-output.txt`.)
Rank distributions, dimensions, ker/image dimensions distinguish all six
orbits, so they are pairwise inequivalent. Thus the F_2 classification has
6 classes, whereas over algebraically closed fields (and over F_3) there are
4. The phenomenon is genuine: the tangent polynomial argument fails over
F_2 because a nonzero polynomial like t(t+1) can vanish on all elements of
F_2; equivalently a cubic can vanish on all F_2^d points without being the
zero polynomial.

## 4. n=4 over an algebraically closed field: exact 10-class list

All matrices below are 4x4 and bases are over Z; scripts verify them over Q
exactly (det polynomial zero, generic rank 3, tangent-space maximality
certificates, and pairwise inequivalence). Let E_{ij} denote standard matrix
units (1-indexed here).

### 4.1 The ten classes

1. **Four compression classes** C(a,a+1), a=0,1,2,3:
   - C(0,1): first column zero (dim 12);
   - C(1,2): T(F^2) subset F^1, zero block rows 2..4, cols 1..2 (dim 10);
   - C(2,3): T(F^3) subset F^2, zero block rows 3..4, cols 1..3 (dim 10);
   - C(3,4): last row zero (dim 12).
2. **Four primitive rank-3 classes** from Eisenbud--Harris 1988, (12), (13)
   and transposes (dimension 4 each). With parameters a,b,c,d:
   (12) =
   `[[c,d,0,0],[0,0,c,d],[-a,0,-b,0],[0,-a,0,-b]]`,
   (13) =
   `[[-b,-d,0,0],[a,0,-c,-d],[-d,0,b,0],[c,a,0,b]]`.
3. **Two 7-dimensional non-primitive classes T and T^T.** T consists of all
   matrices (parameters a,b,c,d,s,t_2,t_3 in F):
   ```
   [ d       0    0    0   ]
   [ t_2     c   d+s   0   ]
   [ t_3    -b    0   d+s  ]
   [ -a      0   -b   -c   ]
   ```
   (dimension 7; the determinant is identically zero because expanding along
   the first row leaves the 3x3 minor [[c,d+s,0],[-b,0,d+s],[0,-b,-c]],
   whose determinant is 0). T is maximal singular; T^T is its transpose.
   Its explicit basis in the script is:
   `-E_{41}`, `-(E_{32}+E_{43})`, `E_{22}-E_{44}`,
   `E_{11}+E_{23}+E_{34}`, `E_{23}+E_{34}`, `E_{21}`, `E_{31}`.

The 4-dimensional matrix D on p.151 of Eisenbud--Harris 1988,
`[[d,0,0,0],[0,c,d,0],[0,-b,0,d],[-a,0,-b,-c]]`, is **not** maximal: it is
contained in T (D is the subspace s=0,t_2=t_3=0 of T). Likewise D^T is
contained in T^T. (The printed formula (6) of Eisenbud--Harris is the
6-dimensional degenerate space with last row zero; the full maximal
nondegenerate preimage of the 3x3 alternating space is T, dimension 7.)

### 4.2 Exact verification (all in `scripts/n4_classes.py`)

For every one of the ten classes the script verifies over Q:
- **Singularity:** expansion of det(sum x_i B_i) as a sparse multivariate
  polynomial (integer coefficients) is identically zero.
- **Rank 3:** explicit parameter vector in `exact-output.txt` has rank 3.
- **Maximality:** it exhibits an explicit finite list of rank-3 matrices A_i
  in V (parameter vectors listed in `data/n4_classes_report.json`) such
  that the hyperplanes tr(adj(A_i)B)=0 have intersection exactly V (exact
  rational rank 16-dim V). Therefore for any B not in V, some A_i has
  tr(adj(A_i)B) != 0, so det(A_i+tB) is a nonconstant polynomial; over an
  algebraically closed infinite field it is nonzero for some t, hence V is
  maximal singular. (For T this uses 9 rank-3 elements; for the other
  classes 4, 6 or 12 elements; row ranks 4,6,12,9 respectively.)
- **Pairwise inequivalence:** exact invariant table separates all 10:
  * dimensions: 12 (C01,C34), 10 (C12,C23), 7 (T,TT), 4 (P12,P13,P12T,P13T);
  * Hilbert functions of the kernel and cokernel modules of the matrix of
    linear forms M(x) (exact rational ranks in degrees 0..1 or 0..4);
  * minimal-degree kernel-generator invariant: under left-right equivalence
    M -> P M Q the kernel column vector transforms by Q^{-1}, so the
    subspace spanned by its components at minimal degree is an invariant
    (recorded for V and for V^T). For example, P12 has minimal kernel degree
    2 with component span generated by
    {x1x3, x1x2, x0x3, x0x2} (all quadrics are cross terms, no rank-1
    square), while P13 has minimal kernel degree 2 with component span
    containing x1^2 and x3^2 (a rank-1 square); hence P12 and P13 are not
    equivalent, and transposition gives P12^T != P13^T. T and T^T have
    kernel Hilbert functions [0,1,7] vs [0,0,1] (degrees 0,1,2).
  The script asserts all ten signatures are distinct (`collisions: []`).

### 4.3 Completeness of the n=4 list

Over an algebraically closed field of characteristic 0:
- By the Fillmore--Laurie--Radjavi 1985 theorem (also used in the register
  sketch), a maximal singular subspace contains a rank n-1 matrix; for n=4
  its generic rank is 3.
- Degenerate maximal spaces (nonzero common kernel or image span of
  dimension <4) are compression spaces: maximality forces common kernel
  dimension 1 (C(0,1)) or common image dimension 3 (C(3,4)).
- Nondegenerate rank-3 spaces of 4x4 matrices are classified by
  Eisenbud--Harris 1988 (Theorems 1.1, 1.2 and the proof of Theorem 1.2 /
  Corollary 1.3): they are compression spaces (giving C(1,2), C(2,3) when
  maximal), primitive spaces ((12),(13) and transposes are the only 4x4
  entries in the list (5),(10)-(13)), or have primitive part the 3x3
  alternating space; in the latter case they are contained in a full
  preimage T (hyperplane domain, dim 7) or its transpose T^T. Therefore
  every maximal singular 4x4 space is equivalent to one of the ten spaces
  above. Each of the ten is proved maximal by the tangent certificates
  above, and pairwise inequivalent; hence the list is exact.

## 5. Files and reproduction

- `reproduce.sh` — one command: compiles the F_2 C enumerator and runs all
  exact checks; regenerates `exact-output.txt` and `data/`.
- `scripts/m3_f2_full.c` — complete RREF enumeration of all subspaces of
  M_3(F_2), maximality by exact E(V) bitsets; output
  `data/m3_f2_full_spaces.txt`.
- `scripts/verify_f2.py` — independent exact verifier for that list.
- `scripts/classify_f2.py` — GL_3(F_2)^2 orbit classification.
- `scripts/m3_chart_enum.py` / `scripts/analyze_chart.py` — F_3 chart
  enumeration and exact maximality extraction.
- `scripts/m3_f3_orbits.py` — F_3 stabilizer orbits and orbit-stabilizer
  total counts (5811).
- `scripts/n4_classes.py` — all n=4 exact certificates and invariants;
  outputs `data/n4_classes_report.json`.
- `exact-output.txt` — complete exact transcript (249 lines) of one
  reproduction run.

**What was not done / open remarks.** The exact n=4 list is established
here over algebraically closed characteristic 0 (all determinant identities
are over Z; tangent certificates reduce to all but finitely many
characteristics and can be checked in any desired char by rerunning the
script in that field). The classification for n>=5 remains open in the
sense stated in the problem: over infinite fields char !=2 there are
infinitely many conjugacy classes (Boralevi et al. Theorem 3.4, Draisma
8-dimensional examples and Paré spaces), so no finite list exists; what is
still required is a parametrisation of conjugacy classes or a structure
theory for primitive spaces of arbitrary rank. Finite-field small-field
phenomena already appear at n=3 over F_2 (6 classes vs 4 geometrically).
