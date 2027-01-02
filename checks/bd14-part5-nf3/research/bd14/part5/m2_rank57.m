// Exact Magma rank certificates for multilinear central polynomials of M_3(F_p)
// at degrees 2..7, for p in {2,3,5} (and degree 7 additionally p=7).
// Member m2, swarm smycr0uz8, direction d12.
//
// Centrality test: for a degree-m coefficient vector a=(a_sigma),
// c(A_1,...,A_m) is scalar for all matrices iff at every tuple of matrix units
// E_{a_i b_i} the off-diagonal entries of c are 0 and the two diagonal
// differences are 0 (8 linear conditions per tuple).
// Tuples are sampled deterministically: tidx_t = (12345 + 314159*t) mod 9^m.
// Each selected row is an exact linear constraint; if the rank of sampled
// constraints reaches an upper bound factorial(m)-dim(PI known span), then the
// full rank equals that value and the central nullity is exact.

function allperms(m)
  if m eq 1 then return [[1]]; end if;
  res := [];
  sub := allperms(m-1);
  for p in sub do
    for pos in [1..m] do
      q := [];
      for i in [1..pos-1] do Append(~q, p[i]); end for;
      Append(~q, m);
      for i in [pos..m-1] do Append(~q, p[i]); end for;
      Append(~res, q);
    end for;
  end for;
  return res;
end function;

procedure procTuple(~entries, tidx, m, a, b, permIndex, F)
  rowbase := 8*tidx;
  offrow := [[0,1,2],[3,0,4],[5,6,0]];
  path := [0 : i in [1..m]];
  nextcand := [1 : i in [1..m]];
  used := [false : i in [1..m]];
  for start in [1..m] do
    for i in [1..m] do used[i] := false; end for;
    path[1] := start; used[start] := true; nextcand[1] := 1;
    level := 1;
    while level ge 1 do
      if level eq m then
        code := 0; for t in [1..m] do code := code*8 + path[t]; end for;
        wi := permIndex[code+1];
        v1 := a[start]; v2 := b[path[m]];
        if v1 ne v2 then Append(~entries, <rowbase+offrow[v1][v2], wi, F!1>);
        else
          if v1 eq 1 then Append(~entries, <rowbase+7, wi, F!1>);
          elif v1 eq 2 then Append(~entries, <rowbase+7, wi, -F!1>); Append(~entries, <rowbase+8, wi, F!1>);
          else Append(~entries, <rowbase+8, wi, -F!1>); end if;
        end if;
        used[path[level]] := false; level := level-1;
      else
        found := false; last := path[level];
        while (nextcand[level] le m) and (not found) do
          pp := nextcand[level]; nextcand[level] := nextcand[level]+1;
          if (not used[pp]) and (a[pp] eq b[last]) then
            level := level+1; path[level] := pp; used[pp] := true; nextcand[level] := 1; found := true;
          end if;
        end while;
        if not found then used[path[level]] := false; level := level-1; end if;
      end if;
    end while;
  end for;
end procedure;

procedure rankSample(p,m,N)
  F := GF(p); perms := allperms(m); nf := #perms;
  permIndex := [0 : i in [0..8^m]];
  for wi in [1..nf] do
    code := 0; for t in [1..m] do code := code*8 + perms[wi][t]; end for;
    permIndex[code+1] := wi;
  end for;
  ntup := 9^m; entries := []; a := [0 : i in [1..m]]; b := [0 : i in [1..m]];
  for t in [0..N-1] do
    tidx := (12345 + 314159*t) mod ntup; temp := tidx;
    for pos in [1..m] do d := temp mod 9; temp := temp div 9; a[pos] := (d div 3)+1; b[pos] := (d mod 3)+1; end for;
    procTuple(~entries, t, m, a, b, permIndex, F);
  end for;
  SM := SparseMatrix(F, 8*N, nf, entries); rk := Rank(SM);
  print "p",p,"m",m,"N",N,"entries",#entries,"rank",rk,"of",nf,"nullity_upper",nf-rk;
end procedure;

function allperms6(m)
  return allperms(m);
end function;

function signperm(p)
  s := 1; n := #p;
  for i in [1..n-1] do
    for j in [i+1..n] do
      if p[i] gt p[j] then s := -s; end if;
    end for;
  end for;
  return s;
end function;

procedure idrank(p)
  // 56 explicit degree-7 consequences of the standard identity s_6:
  // 14 left/right multiples, 42 ordered product insertions x_a x_b into one slot.
  F := GF(p);
  perms := allperms(7); nf := #perms;
  permIndex := [0 : i in [0..8^7]];
  for wi in [1..nf] do
    code := 0; for t in [1..7] do code := code*8 + perms[wi][t]; end for;
    permIndex[code+1] := wi;
  end for;
  polys := [];
  for miss in [1..7] do
    vars := [x : x in [1..7] | x ne miss];
    for side in [0,1] do
      coeffs := []; sub := allperms(6);
      for perm in sub do
        s := signperm(perm);
        word := side eq 0 select [miss] cat [vars[perm[t]] : t in [1..6]] else [vars[perm[t]] : t in [1..6]] cat [miss];
        code := 0; for t in [1..7] do code := code*8 + word[t]; end for;
        Append(~coeffs, <permIndex[code+1], F!s>);
      end for;
      Append(~polys, coeffs);
    end for;
  end for;
  for a in [1..7] do
    for b in [1..7] do
      if a ne b then
        vars := [x : x in [1..7] | (x ne a) and (x ne b)];
        args := [];
        for v in vars do Append(~args, [v]); end for;
        Append(~args, [a,b]);
        coeffs := []; sub := allperms(6);
        for perm in sub do
          s := signperm(perm);
          word := [];
          for t in [1..6] do word cat:= args[perm[t]]; end for;
          code := 0; for t in [1..7] do code := code*8 + word[t]; end for;
          Append(~coeffs, <permIndex[code+1], F!s>);
        end for;
        Append(~polys, coeffs);
      end if;
    end for;
  end for;
  np := #polys; entries := [];
  for ri in [1..np] do
    for e in polys[ri] do
      if e[2] ne 0 then Append(~entries, <ri, e[1], e[2]>); end if;
    end for;
  end for;
  SM := SparseMatrix(F, np, nf, entries); rk := Rank(SM);
  print "p",p,"degree7_consequences_of_s6_polys",np,"rank",rk;
end procedure;

for p in [2,3,5] do
  rankSample(p,2,500);
  rankSample(p,3,2000);
  rankSample(p,4,10000);
  rankSample(p,5,30000);
  rankSample(p,6,20000);
end for;
for p in [2,3,5,7] do
  rankSample(p,7,30000);
  idrank(p);
end for;
