/-!
P2 finite checks (native Lean 4, no Mathlib imports).

Each Boolean below is evaluated by `#eval` after native compilation:
  lean -c research/p2/Lean/p2_finite_checks.c research/p2/Lean/p2_finite_checks.lean
  leanc -O2 research/p2/Lean/p2_finite_checks.c -o research/p2/Lean/p2_finite_checks
  ./research/p2/Lean/p2_finite_checks
All equality tests are exact arithmetic modulo p.
-/

def allVecs : Nat → Nat → List (List Nat)
  | 0, _ => [[]]
  | k+1, p => (List.range p).flatMap (fun x => (allVecs k p).map (fun v => x :: v))

def zeroVec (k : Nat) : List Nat := List.replicate k 0

def matAdd (p : Nat) (A B : List Nat) : List Nat :=
  (List.range A.length).map (fun i => (A.getD i 0 + B.getD i 0) % p)
def matSub (p : Nat) (A B : List Nat) : List Nat :=
  (List.range A.length).map (fun i => (A.getD i 0 + p - B.getD i 0) % p)
def matScale (p c : Nat) (A : List Nat) : List Nat :=
  (List.range A.length).map (fun i => (c * A.getD i 0) % p)
def matMul (n p : Nat) (A B : List Nat) : List Nat :=
  (List.range (n*n)).map (fun k =>
    let i := k / n
    let j := k % n
    (List.range n).foldl (fun acc t =>
      (acc + (A.getD (i*n+t) 0) * (B.getD (t*n+j) 0)) % p) 0)
def matComm (n p : Nat) (A B : List Nat) : List Nat :=
  matSub p (matMul n p A B) (matMul n p B A)
def eye (n p : Nat) : List Nat :=
  (List.range (n*n)).map (fun k => if (k / n) == (k % n) then 1 % p else 0)
def matPow (n p : Nat) (A : List Nat) (k : Nat) : List Nat :=
  (List.range k).foldl (fun R _ => matMul n p R A) (eye n p)
def isZero (A : List Nat) : Bool := A.all (fun x => x == 0)
def matEq (A B : List Nat) : Bool := A == B

/-! ### BD-10: M_2(F_2), extra Lie derivation D(X)=x21*E12 -/
def p2 : Nat := 2
def m2all : List (List Nat) := allVecs 4 2

def D2 (X : List Nat) : List Nat := [0, (X.getD 2 0) % 2, 0, 0]
def tau2 (lam : Nat) (X : List Nat) : List Nat :=
  let tr := ((X.getD 0 0) + (X.getD 3 0)) % 2
  if lam == 0 then [0,0,0,0] else [tr,0,0,tr]

def bd10_D2_additive : Bool :=
  m2all.all fun X => m2all.all fun Y =>
    matEq (D2 (matAdd p2 X Y)) (matAdd p2 (D2 X) (D2 Y))
def bd10_D2_lie : Bool :=
  m2all.all fun X => m2all.all fun Y =>
    matEq (D2 (matComm 2 p2 X Y))
      (matAdd p2 (matComm 2 p2 (D2 X) Y) (matComm 2 p2 X (D2 Y)))
def bd10_D2_not_derivation : Bool :=
  m2all.any fun X => m2all.any fun Y =>
    !(matEq (D2 (matMul 2 p2 X Y))
        (matAdd p2 (matMul 2 p2 (D2 X) Y) (matMul 2 p2 X (D2 Y))))
def bd10_D2_not_inner_plus_central : Bool :=
  m2all.all fun A => [0,1].all fun lam => m2all.any fun X =>
    !(matEq (D2 X) (matAdd p2 (matComm 2 p2 A X) (tau2 lam X)))

/-! ### BD-04: extra commuting trace t(X)=X-x22 I on M_2(F_3), n=3 -/
def p3 : Nat := 3
def m2f3all : List (List Nat) := allVecs 4 3
def t3 (X : List Nat) : List Nat :=
  let x22 := X.getD 3 0
  [(X.getD 0 0 + 3 - x22) % 3, X.getD 1 0 % 3, X.getD 2 0 % 3, (x22 + 3 - x22) % 3]
def M3add (X Y Z : List Nat) : List Nat :=
  let coord := (List.range 4).map (fun k =>
    ((X.getD k 0 % 3) * (Y.getD k 0 % 3) * (Z.getD k 0 % 3)) % 3)
  let s := ((X.getD 3 0) * (Y.getD 3 0) * (Z.getD 3 0)) % 3
  [ (coord.getD 0 0 + 3 - s) % 3, coord.getD 1 0 % 3,
    coord.getD 2 0 % 3, (coord.getD 3 0 + 3 - s) % 3 ]
def bd04_t3_commutes : Bool :=
  m2f3all.all fun X => matEq (matComm 2 3 (t3 X) X) (zeroVec 4)
def bd04_t3_is_trace : Bool :=
  m2f3all.all fun X => matEq (t3 X) (M3add X X X)
-- In char 3, t3 is not a derivation either:
def bd04_t3_not_derivation : Bool :=
  m2f3all.any fun X => m2f3all.any fun Y =>
    !(matEq (t3 (matMul 2 3 X Y))
        (matAdd 3 (matMul 2 3 (t3 X) Y) (matMul 2 3 X (t3 Y))))

/-! ### BD-08: base example A=E11, B=E12, [[T,B],A]^2=0 in M_n(F_2), n=2,3,4 -/
def unitMat (n : Nat) (i j : Nat) : List Nat :=
  (List.range (n*n)).map (fun k => if (k / n) == i && (k % n) == j then 1 else 0)
def checkBase (n : Nat) : Bool :=
  let A := unitMat n 0 0
  let B := unitMat n 0 1
  let allT := allVecs (n*n) 2
  allT.all fun T =>
    let X := matComm n 2 (matComm n 2 T B) A
    isZero (matMul n 2 X X)

/-! ### BD-08: new example in T_2(F_3), A=E11, B=E11+E12 -/
def t2add (X Y : List Nat) : List Nat :=
  [(X.getD 0 0 + Y.getD 0 0) % 3, (X.getD 1 0 + Y.getD 1 0) % 3,
   (X.getD 2 0 + Y.getD 2 0) % 3]
def t2sub (X Y : List Nat) : List Nat :=
  [(X.getD 0 0 + 3 - Y.getD 0 0) % 3, (X.getD 1 0 + 3 - Y.getD 1 0) % 3,
   (X.getD 2 0 + 3 - Y.getD 2 0) % 3]
def t2mul (X Y : List Nat) : List Nat :=
  [(X.getD 0 0 * Y.getD 0 0) % 3,
   (X.getD 0 0 * Y.getD 1 0 + X.getD 1 0 * Y.getD 2 0) % 3,
   (X.getD 2 0 * Y.getD 2 0) % 3]
def t2comm (X Y : List Nat) : List Nat := t2sub (t2mul X Y) (t2mul Y X)
def t2all : List (List Nat) := allVecs 3 3
def t2A : List Nat := [1,0,0]
def t2B : List Nat := [1,1,0]
def td (X : List Nat) : List Nat := t2comm X t2B  -- [X,B]
def tg (X : List Nat) : List Nat := t2comm X t2A  -- [X,A]
def t2isDer (d : List Nat → List Nat) : Bool :=
  t2all.all fun X => t2all.all fun Y =>
    matEq (d (t2add X Y)) (t2add (d X) (d Y)) &&
    matEq (d (t2mul X Y)) (t2add (t2mul (d X) Y) (t2mul X (d Y)))
def bd08_t2_derivations : Bool := t2isDer td && t2isDer tg
def bd08_t2_dg_nilpotent : Bool :=
  t2all.all fun T => isZero (t2mul (td (tg T)) (td (tg T)))
def bd08_t2_gd_nilpotent : Bool :=
  t2all.all fun T => isZero (t2mul (tg (td T)) (tg (td T)))
def bd08_t2_noncommuting : Bool :=
  t2all.any fun T => !(matEq (td (tg T)) (tg (td T)))
def bd08_t2_neither_shift_nilpotent : Bool :=
  [0,1,2].all fun a => [0,1,2].all fun b =>
    !(isZero (t2mul (t2add t2A [a,0,a]) (t2add t2A [a,0,a]))) &&
    !(isZero (t2mul (t2add t2B [b,0,b]) (t2add t2B [b,0,b])))

#eval ("bd10_D2_additive", bd10_D2_additive)
#eval ("bd10_D2_lie", bd10_D2_lie)
#eval ("bd10_D2_not_derivation", bd10_D2_not_derivation)
#eval ("bd10_D2_not_inner_plus_central", bd10_D2_not_inner_plus_central)
#eval ("bd04_t3_commutes", bd04_t3_commutes)
#eval ("bd04_t3_is_trace", bd04_t3_is_trace)
#eval ("bd04_t3_not_derivation", bd04_t3_not_derivation)
#eval ("checkBase2", checkBase 2)
#eval ("checkBase3", checkBase 3)
#eval ("checkBase4", checkBase 4)
#eval ("bd08_t2_derivations", bd08_t2_derivations)
#eval ("bd08_t2_dg_nilpotent", bd08_t2_dg_nilpotent)
#eval ("bd08_t2_gd_nilpotent", bd08_t2_gd_nilpotent)
#eval ("bd08_t2_noncommuting", bd08_t2_noncommuting)
#eval ("bd08_t2_neither_shift_nilpotent", bd08_t2_neither_shift_nilpotent)

/-! ### BD-04 non-decomposition certificate for t3 (inside W_3 ambient space) -/
def sepL : List Nat := [0,0,0,0,0,0,2,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
def t3ambient : List Nat := [2,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
def decBasis : List (List Nat) :=
  [
    [0,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,2,0,0,1,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,0,0,2,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0],
    [0,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,1,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,1,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0],
    [0,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,1,0,0],
    [1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1]
  ]
def dot3 (l v : List Nat) : Nat :=
  let k := min l.length v.length
  (List.range k).foldl (fun acc i =>
    (acc + (l.getD i 0) * (v.getD i 0)) % 3) 0
def bd04_t3_not_decomposable : Bool :=
  (decBasis.all fun v => dot3 sepL v == 0) && (dot3 sepL t3ambient != 0)
#eval ("bd04_t3_not_decomposable", bd04_t3_not_decomposable)
