# Finite checks for BD-04, BD-08, BD-10 and BD-71

Exact certificates and standalone checkers for the special-algebra tests of
four items of the derivations register:

- BD-04: the degree hypothesis in commuting traces (Brešar 2004, p. 377).
- BD-08: nilpotent-product derivations (Brešar--Šemrl 1999, p. 1274).
- BD-10: the $S_4$ hypothesis in Lie derivations (Brešar 1993, p. 528).
- BD-71: Herstein's Problem 3, every Lie derivation of a simple ring is a
  derivation plus a central map (Herstein 1961, Problem 3, p. 529). It is
  refuted in characteristic $2$ by $M_2(\mathbb F_2)$.

## Dependencies

Python 3 (standard library only), g++ (C++17), Lean 4.37.0 with `lean` and
`leanc` on PATH, and `sha256sum` from coreutils. No Mathlib is needed.

## Reproduction

Run from this directory:

```bash
bash run_checks.sh
```

The command checks `SHA256SUMS`, runs each checker, compares every output with
the captured file under `outputs/`, compiles and runs the C++ search, and runs
the native Lean checks. It prints `ALL BD04-BD08-BD10 FINITE CHECKS PASSED`
with exit code 0. The run takes about two minutes.

## What is checked

- `research/bd71/check_bd71.py` verifies the counterexample to BD-71: the
  simple ring $M_2(\mathbb F_2)$ has the Lie derivation $D(E_{21})=E_{12}$
  with $D(E_{11})=D(E_{12})=D(E_{22})=0$; the space of Lie derivations has
  dimension $7$, the derivations have dimension $3$, the central maps
  vanishing on commutators have dimension $1$, and $D$ lies outside their
  sum (dimension $4$). The argument is given below.
- `research/p2/run_bd10.py` computes the dimensions of the spaces of Lie
  derivations, derivations and additive central maps of $M_n(\mathbb F_p)$ and
  enumerates all subrings of $M_2(\mathbb F_2)$, $M_2(\mathbb F_3)$ and
  $M_2(\mathbb F_5)$. It also prints the explicit characteristic-two Lie
  derivation $D(E_{21})=E_{12}$ of $M_2(\mathbb F_2)$.
- `research/p2/run_bd04.py` computes the dimension of the space of commuting
  traces and of the decomposition subspace for $M_2(\mathbb F_p)$ and
  $M_3(\mathbb F_p)$ and prints explicit failures for
  $\operatorname{char}\le n$.
- `research/p2/search_m3f2.cpp` and `research/p2/run_bd08.py` enumerate the
  noncommuting pairs with nilpotent product range in $M_2(\mathbb F_2)$,
  $M_2(\mathbb F_3)$ and $M_3(\mathbb F_2)$, test the base example, and print
  the new non-base example in $T_2(F)$. The file
  `research/p2/m3f2_solutions.txt` lists the 1344 pairs in $M_3(\mathbb F_2)$.
- `research/p2/Lean/p2_finite_checks.lean` checks the same finite statements
  natively in Lean 4 (no Mathlib). It has 16 Boolean checks, all `true`.

## BD-71: the characteristic-two counterexample

Herstein asks (Herstein 1961, Problem 3, p. 529) whether every Lie derivation
of a simple ring is an ordinary derivation plus an additive map into the
centre. The answer is no.

Let $R=M_2(\mathbb F_2)$, a simple ring of characteristic $2$, and let
$D:R\to R$ be the $\mathbb F_2$-linear map with
$D(E_{21})=E_{12}$ and $D(E_{11})=D(E_{12})=D(E_{22})=0$. The check over all
pairs of basis elements gives
$D([x,y])=[D(x),y]+[x,D(y)]$, so $D$ is a Lie derivation. It is not a
derivation: $E_{21}E_{11}=E_{21}$ gives $D(E_{21}E_{11})=E_{12}$, while
$D(E_{21})E_{11}+E_{21}D(E_{11})=E_{12}E_{11}=0$.

Now suppose $d=\delta+\tau$ is a Lie derivation with $\delta$ a derivation
and $\tau$ an additive map into the centre $Z(R)=\mathbb F_2 I$. Then
$d([x,y])=\delta([x,y])+\tau([x,y])$, while
$[d(x),y]+[x,d(y)]=\delta([x,y])$ because $\tau(x)$ and $\tau(y)$ are
central; hence $\tau([x,y])=0$ for all $x,y$. Every additive map
$R\to\mathbb F_2$ is $\mathbb F_2$-linear, so $\tau(X)=l(X)I$ with $l$
additive and $l([R,R])=0$. Since $[R,R]$ is the three-dimensional space of
trace-zero matrices, $l$ is a multiple of the trace and the central maps
form a space of dimension $1$. All derivations of $M_2(\mathbb F_2)$ are
inner, of dimension $3$. So the Lie derivations that are derivations plus
central maps form a space of dimension $3+1=4$. The space of all Lie
derivations has dimension $7$, and $D$ lies outside the $4$-dimensional
sum (`check_bd71.py` prints the exact ranks). Hence $D$ is a Lie derivation
that is not a derivation plus an additive map into the centre.

The characteristic not $2$ case is the theorem of Beidar--Brešar--Chebotar--
Martindale, *On Herstein's Lie map conjectures* I--III. The native Lean
file `research/p2/Lean/p2_finite_checks.lean` checks the same witness with
`bd10_D2_additive`, `bd10_D2_lie` and `bd10_D2_not_inner_plus_central`.

## Data

`outputs/bd10.txt`, `outputs/bd04.txt`, `outputs/bd08.txt`,
`outputs/bd71.txt` and `outputs/lean-eval.txt` are the exact outputs
captured on 2026-12-29 and 2026-12-30. Every file in this directory is
listed in `SHA256SUMS`.
