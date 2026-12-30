/-
BD-72 finite Lean certificates (pure Lean 4, no imports).

Exact arithmetic over F_p, p = 2 and 3.  Every Boolean below is evaluated
after native compilation:
  lean -c research/bd72/Lean/bd72_checks.c research/bd72/Lean/bd72_checks.lean
  leanc -O2 research/bd72/Lean/bd72_checks.c -o research/bd72/Lean/bd72_checks
  ./research/bd72/Lean/bd72_checks

Certificate A: T_2(F_p), f_3(x,y,z) = z(xy-yx), and the linear map
  D(aE11+bE12+cE22) = (-a)E11 + (c-2a)E22, D(E12)=0
is an f_3-derivation and is not in Der(T_2)+Hom(T_2,Z(T_2)) restricted to
central maps killing f_3(A,A,A).  'Standard' is tested without assuming any
classification of derivations: all p^9 linear maps are enumerated.

Certificate B: f_4 = [x_1,x_2][x_3,x_4] and [[x_1,x_2],[x_3,x_4]] vanish on
all degree-4 basis tuples of T_2(F_p), so every linear map is an f_4-derivation.
-/

def allVecs : Nat → Nat → List (List Nat)
  | 0, _ => [[]]
  | k+1, p => (List.range p).flatMap (fun x => (allVecs k p).map (fun v => x :: v))

def vecAdd (p : Nat) (A B : List Nat) : List Nat :=
  (List.range A.length).map (fun i => (A.getD i 0 + B.getD i 0) % p)

def vecSub (p : Nat) (A B : List Nat) : List Nat :=
  (List.range A.length).map (fun i => (A.getD i 0 + p - (B.getD i 0 % p)) % p)

def vecScale (p c : Nat) (A : List Nat) : List Nat :=
  (List.range A.length).map (fun i => (c * A.getD i 0) % p)

def vecEq (A B : List Nat) : Bool := A == B

def isZeroVec (A : List Nat) : Bool := A.all (fun x => x == 0)

/-- T_2 matrix [[a,b],[0,c]] encoded by [a,b,c]. -/
def t2mul (p : Nat) (X Y : List Nat) : List Nat :=
  let a := X.getD 0 0; let b := X.getD 1 0; let c := X.getD 2 0
  let d := Y.getD 0 0; let e := Y.getD 1 0; let f := Y.getD 2 0
  [(a*d) % p, (a*e + b*f) % p, (c*f) % p]

def t2comm (p : Nat) (X Y : List Nat) : List Nat :=
  vecSub p (t2mul p X Y) (t2mul p Y X)

def t2add (p : Nat) (X Y : List Nat) : List Nat := vecAdd p X Y

def basis2 : List (List Nat) := [[1,0,0],[0,1,0],[0,0,1]]

/-- f_3(x,y,z) = z[x,y] = z(xy-yx). -/
def f3 (p : Nat) (X Y Z : List Nat) : List Nat :=
  t2mul p Z (t2comm p X Y)

/-- D(a,b,c)=(-a,0,c-2a), the uniform counterexample for f_3=z[x,y]. -/
def D3 (p : Nat) (X : List Nat) : List Nat :=
  let a := X.getD 0 0 % p
  let c := X.getD 2 0 % p
  [((p - a) % p), 0, ((c + p - ((2*a) % p)) % p)]

def D3flat (p : Nat) : List Nat :=
  let a := 1 % p
  let c := 0
  [((p - a) % p), 0, ((c + p - ((2*a) % p)) % p), 0,0,0, 0,0,1 % p]

/-- Apply a linear map encoded by images of E11,E12,E22 (length 9) to X. -/
def applyMap (p : Nat) (M : List Nat) (X : List Nat) : List Nat :=
  let x0 := X.getD 0 0; let x1 := X.getD 1 0; let x2 := X.getD 2 0
  let col0 := [M.getD 0 0, M.getD 1 0, M.getD 2 0]
  let col1 := [M.getD 3 0, M.getD 4 0, M.getD 5 0]
  let col2 := [M.getD 6 0, M.getD 7 0, M.getD 8 0]
  vecAdd p (vecAdd p (vecScale p x0 col0) (vecScale p x1 col1)) (vecScale p x2 col2)

def mapAdd (p : Nat) (M N : List Nat) : List Nat := vecAdd p M N

def isDerivation (p : Nat) (M : List Nat) : Bool :=
  basis2.all fun X => basis2.all fun Y =>
    vecEq (applyMap p M (t2mul p X Y))
      (vecAdd p (t2mul p (applyMap p M X) Y) (t2mul p X (applyMap p M Y)))

def isCentralValued (p : Nat) (M : List Nat) : Bool :=
  (allVecs 3 p).all fun X =>
    let Y := applyMap p M X
    (Y.getD 0 0 == Y.getD 2 0) && (Y.getD 1 0 == 0)

def killsF3Values (p : Nat) (M : List Nat) : Bool :=
  basis2.all fun X => basis2.all fun Y => basis2.all fun Z =>
    isZeroVec (applyMap p M (f3 p X Y Z))

def derivMaps (p : Nat) : List (List Nat) :=
  (allVecs 9 p).filter (isDerivation p)

def admissibleGammaMaps (p : Nat) : List (List Nat) :=
  (allVecs 9 p).filter (fun M => isCentralValued p M && killsF3Values p M)

def standardContainsD (p : Nat) : Bool :=
  (derivMaps p).any fun d =>
    (admissibleGammaMaps p).any fun g =>
      vecEq (mapAdd p d g) (D3flat p)

def isF3Derivation (p : Nat) : Bool :=
  (allVecs 3 p).all fun X => (allVecs 3 p).all fun Y => (allVecs 3 p).all fun Z =>
    let lhs := applyMap p (D3flat p) (f3 p X Y Z)
    let rhs := vecAdd p (vecAdd p (f3 p (applyMap p (D3flat p) X) Y Z)
                              (f3 p X (applyMap p (D3flat p) Y) Z))
                       (f3 p X Y (applyMap p (D3flat p) Z))
    vecEq lhs rhs

/-- Degree-4 commutator products on T_2. -/
def f4prod (p : Nat) (X1 X2 X3 X4 : List Nat) : List Nat :=
  t2mul p (t2comm p X1 X2) (t2comm p X3 X4)

def f4double (p : Nat) (X1 X2 X3 X4 : List Nat) : List Nat :=
  t2comm p (t2comm p X1 X2) (t2comm p X3 X4)

def degree4ZeroBasis (p : Nat) : Bool :=
  basis2.all fun X1 => basis2.all fun X2 => basis2.all fun X3 => basis2.all fun X4 =>
    isZeroVec (f4prod p X1 X2 X3 X4) && isZeroVec (f4double p X1 X2 X3 X4)

def checkPrime (p : Nat) : List (String × Bool) :=
  let dm := derivMaps p
  let gm := admissibleGammaMaps p
  [
    ("isF3Derivation", isF3Derivation p),
    ("D3_additive_on_all", (allVecs 3 p).all fun X => (allVecs 3 p).all fun Y =>
       vecEq (applyMap p (D3flat p) (t2add p X Y))
             (t2add p (applyMap p (D3flat p) X) (applyMap p (D3flat p) Y))),
    ("D3_matches_table", vecEq (applyMap p (D3flat p) [1,0,0]) (D3 p [1,0,0])
                         && vecEq (applyMap p (D3flat p) [0,1,0]) (D3 p [0,1,0])
                         && vecEq (applyMap p (D3flat p) [0,0,1]) (D3 p [0,0,1])),
    ("Der_dimension_exponent", dm.length == p*p),
    ("Gamma_admissible_dimension_exponent", gm.length == p*p),
    ("D3_not_standard", !standardContainsD p),
    ("degree4_comm_identities_zero_on_basis", degree4ZeroBasis p)
  ]

def main : IO Unit := do
  for p in [2, 3] do
    IO.println s!"p={p}"
    for (name, ok) in checkPrime p do
      IO.println s!"  {name} = {ok}"

