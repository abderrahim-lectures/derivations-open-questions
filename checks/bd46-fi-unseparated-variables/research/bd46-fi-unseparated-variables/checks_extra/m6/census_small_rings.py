#!/usr/bin/env python3
"""Exact exhaustive censuses of ALL arbitrary maps on small commutative rings.

Rings: F_3 (3 elements), F_4, F_2[e]/(e^2), F_2 x F_2 (4 elements each).
All arithmetic is exact integer arithmetic on explicit tables; no randomness.

For each ring and each of the equations
  (xy)   f(x) g(y) = h(x y)
  (yx)   f(x) g(y) = h(y x)
  (prod) f(x) g(y) = f(x y)
we enumerate every pair of maps f,g: R -> R (h is forced by h(y)=f(1)g(y)),
record the exact number of solutions, the number of orbits under ring
automorphisms acting by precomposition, and verify the structural predictions:
  * fields (F_3,F_4): full Theorem B classification of E_xy/E_yx and
    Theorem E_prod classification;
  * all four rings: the unit-endpoint parametrization (Theorem A) on the
    subset where f(1),g(1) are units.
"""
from itertools import product
import json

class Ring:
    def __init__(self, name, q, add, mul, one, autos):
        self.name = name; self.q = q; self.elems = list(range(q))
        self.add = add; self.mul = mul; self.one = one
        self.autos = autos  # list of tuples sigma[x]
        # sanity checks: associativity, distributivity, identity, automorphisms
        for a in range(q):
            assert mul(a, one) == a and mul(one, a) == a
        for a in range(q):
            for b in range(q):
                for c in range(q):
                    assert mul(mul(a,b),c) == mul(a,mul(b,c))
                    assert mul(a,add(b,c)) == add(mul(a,b), mul(a,c))
                    assert mul(add(a,b),c) == add(mul(a,c), mul(b,c))
        for sig in autos:
            assert sorted(sig) == list(range(q))
            assert sig[one] == one
            for a in range(q):
                for b in range(q):
                    assert sig[add(a,b)] == add(sig[a], sig[b])
                    assert sig[mul(a,b)] == mul(sig[a], sig[b])
    def zero_map(self):
        return tuple(0 for _ in range(self.q))

def make_F3():
    q=3
    add=lambda a,b:(a+b)%3
    mul=lambda a,b:(a*b)%3
    return Ring("F_3", q, add, mul, 1, [tuple(range(3))])

def make_F4():
    # elements encoded a + 2*b meaning a + b*u, u^2 = u + 1 over F_2
    def add(x,y): return x ^ y
    def mul(x,y):
        a, b = x & 1, (x >> 1) & 1
        c, d = y & 1, (y >> 1) & 1
        const = (a & c) ^ (b & d)
        ucoef = (a & d) ^ (b & c) ^ (b & d)
        return const | (ucoef << 1)
    # Frobenius a+b u -> a+b u^2 = a+b(u+1) = (a+b)+b u
    frob = tuple((((x & 1) ^ ((x >> 1) & 1)) | (((x >> 1) & 1) << 1)) for x in range(4))
    return Ring("F_4", 4, add, mul, 1, [tuple(range(4)), frob])

def make_dual():
    # F_2[e]/(e^2), encoded a + 2*b = a + b e
    def add(x,y): return x ^ y
    def mul(x,y):
        a, b = x & 1, (x >> 1) & 1
        c, d = y & 1, (y >> 1) & 1
        return (a & c) | (((a & d) ^ (b & c)) << 1)
    return Ring("F_2[e]/e^2", 4, add, mul, 1, [tuple(range(4))])

def make_F2xF2():
    # encoded a + 2*b = (a,b), multiplication coordinatewise
    def add(x,y): return x ^ y
    def mul(x,y): return x & y
    def swap(x): return ((x & 1) << 1) | ((x >> 1) & 1)
    return Ring("F_2 x F_2", 4, add, mul, 3,
                [tuple(range(4)), tuple(swap(x) for x in range(4))])

def all_maps(R):
    return list(product(range(R.q), repeat=R.q))

def solve_counts(R, maps):
    """Return dict of solution-pair sets for equations xy, yx, prod."""
    q = R.q; mul=R.mul; one=R.one
    zero = R.zero_map()
    sol_xy=set(); sol_yx=set(); sol_prod=set()
    # precompute multiplication table
    M = [[mul(a,b) for b in range(q)] for a in range(q)]
    for idx_f, f in enumerate(maps):
        F = f[one]
        for g in maps:
            # h forced by x=1: h(y)=F*g(y)
            h = tuple(M[F][g[y]] for y in range(q))
            ok_xy=True; ok_yx=True; ok_prod=True
            for x in range(q):
                fx=f[x]
                for y in range(q):
                    lhs=M[fx][g[y]]
                    if lhs != h[M[x][y]]:
                        ok_xy=False
                    if lhs != h[M[y][x]]:
                        ok_yx=False
                    if lhs != f[M[x][y]]:
                        ok_prod=False
                    if not (ok_xy or ok_yx or ok_prod):
                        break
                if not (ok_xy or ok_yx or ok_prod):
                    break
            if ok_xy: sol_xy.add((f,g))
            if ok_yx: sol_yx.add((f,g))
            if ok_prod: sol_prod.add((f,g))
    return {"xy":sol_xy, "yx":sol_yx, "prod":sol_prod}

def orbit_count(R, sol):
    """Orbits under precomposition by Aut(R): f -> f o sigma, g -> g o sigma."""
    seen=set(); orbits=0
    for (f,g) in sol:
        if (f,g) in seen: continue
        orbits+=1
        for sig in R.autos:
            fp = tuple(f[sig[x]] for x in range(R.q))
            gp = tuple(g[sig[x]] for x in range(R.q))
            seen.add((fp,gp))
    return orbits

def mul_maps(R):
    """All unital multiplicative maps R->R (arbitrary maps, no additivity)."""
    res=[]
    for psi in all_maps(R):
        if psi[R.one] != R.one: continue
        ok=True
        for a in range(R.q):
            for b in range(R.q):
                if psi[R.mul(a,b)] != R.mul(psi[a],psi[b]):
                    ok=False; break
            if not ok: break
        if ok: res.append(psi)
    return res

def unexpected_solutions(R, maps):
    """Map x -> multiplicative unital? Return nondegenerate factorization check."""
    pass

def rsub(R, x, y):
    return (x - y) % R.q if R.name == "F_3" else (x ^ y)

def verify_regular_endpoint(R, sol):
    """Verify Theorem A+ on all solutions with F=f(1) or G=g(1) a unit:
    they are exactly f=F a, g=a G, h=F a G with a(1)=1 and
    F [a(x)a(y)-a(xy)] G = 0 for all x,y (commutative rings: xy=yx)."""
    units=[u for u in range(R.q) if any(R.mul(u,v)==R.one and R.mul(v,u)==R.one for v in range(R.q))]
    originals=all_maps(R)
    predicted=set()
    for a in originals:
        if a[R.one] != R.one:
            continue
        for F in range(R.q):
            for G in range(R.q):
                if not (F in units or G in units):
                    continue
                ok=True
                for x in range(R.q):
                    for y in range(R.q):
                        D = rsub(R, R.mul(a[x], a[y]), a[R.mul(x, y)])
                        if R.mul(R.mul(F, D), G) != 0:
                            ok=False; break
                    if not ok: break
                if ok:
                    f=tuple(R.mul(F,a[x]) for x in range(R.q))
                    g=tuple(R.mul(a[x],G) for x in range(R.q))
                    predicted.add((f,g))
    actual=set()
    for (f,g) in sol:
        if f[R.one] in units or g[R.one] in units:
            actual.add((f,g))
    return {"predicted":len(predicted), "actual":len(actual),
            "equal":predicted==actual, "predicted_subset_of_sol":predicted.issubset(sol)}

def verify_units(R, sol):
    """Verify Theorem A: among solutions with f(1),g(1) units, exactly those
    f=F*psi, g=psi*G, h=F*psi*G with F,G units and psi unital multiplicative."""
    units=[u for u in range(R.q) if any(R.mul(u,v)==R.one and R.mul(v,u)==R.one for v in range(R.q))]
    psis=mul_maps(R)
    predicted=set()
    for F in units:
        for G in units:
            for psi in psis:
                f=tuple(R.mul(F,psi[x]) for x in range(R.q))
                g=tuple(R.mul(psi[x],G) for x in range(R.q))
                predicted.add((f,g))
    actual=set()
    for (f,g) in sol:
        F=f[R.one]; G=g[R.one]
        # units only
        if F in units and G in units:
            actual.add((f,g))
    return {
        "num_units":len(units), "num_unital_mult_maps":len(psis),
        "predicted_unit_solutions":len(predicted),
        "actual_unit_solutions":len(actual),
        "equal": predicted==actual,
        "predicted_subset_of_sol": predicted.issubset(sol),
        "units":units, "psis":psis
    }

def verify_field_classification(R, sol):
    """For commutative fields: check Theorem B nondeg parametrization + degenerate."""
    nonunits=[u for u in range(R.q) if u!=0]
    psis=mul_maps(R)
    predicted=set()
    # degenerate: h=0 and (f=0 or g=0). Since h(y)=F g(y)=0 for all y iff F=0 or g=0.
    # f(x)g(y)=0 for all iff f=0 or g=0 in a domain. In field: h=0 and (f=0 or g=0).
    zero=R.zero_map()
    for f in all_maps(R):
        for g in all_maps(R):
            if (f==zero or g==zero):
                # h=F*g is zero automatically
                predicted.add((f,g))
    for F in nonunits:
        for G in nonunits:
            for psi in psis:
                f=tuple(R.mul(F,psi[x]) for x in range(R.q))
                g=tuple(R.mul(psi[x],G) for x in range(R.q))
                predicted.add((f,g))
    return {
        "num_unital_mult_maps":len(psis),
        "predicted_size":len(predicted),
        "actual_size":len(sol),
        "equal": predicted==sol,
        "psis":psis
    }

def verify_Eprod_domain(R, sol):
    """For domain: E_prod solutions = {f=0, g arbitrary} U {g unital mult, f=F g, F nonzero}."""
    zero=R.zero_map()
    psis=mul_maps(R)
    predicted=set()
    allmaps=all_maps(R)
    for g in allmaps:
        predicted.add((zero,g))
    for G_nonzero in range(1,R.q) if R.q==3 or R.q==4 else []:
        pass
    # Fields: nonzero F (in F3/F4 all nonzero)
    # more generally use nonzero elements for field
    nonzero=[u for u in range(R.q) if u!=0]
    # require domain: every nonzero invertible; here check via field property
    for psi in psis:
        for F in nonzero:
            f=tuple(R.mul(F,psi[x]) for x in range(R.q))
            predicted.add((f,psi))
    return {
        "predicted_size":len(predicted),
        "actual_size":len(sol),
        "equal":predicted==sol,
        "psis":psis
    }

def main():
    out={}
    rings=[make_F3(), make_F4(), make_dual(), make_F2xF2()]
    for R in rings:
        maps=all_maps(R)
        sols=solve_counts(R, maps)
        entry={
            "ring":R.name,
            "num_elements":R.q,
            "num_arbitrary_maps":len(maps),
            "automorphism_count":len(R.autos),
            "counts":{k:len(v) for k,v in sols.items()},
            "orbits_under_Aut":{k:orbit_count(R,v) for k,v in sols.items()},
        }
        entry["unit_endpoint_check_xy"]=verify_units(R, sols["xy"])
        entry["unit_endpoint_check_yx"]=verify_units(R, sols["yx"])
        entry["regular_endpoint_check_xy"]=verify_regular_endpoint(R, sols["xy"])
        entry["regular_endpoint_check_yx"]=verify_regular_endpoint(R, sols["yx"])
        # all rings commutative so xy and yx solution sets should coincide
        entry["xy_equals_yx"]= sols["xy"]==sols["yx"]
        if R.name in ("F_3","F_4"):
            entry["field_theorem_check_xy"]=verify_field_classification(R, sols["xy"])
            entry["field_theorem_check_yx"]=verify_field_classification(R, sols["yx"])
            ep=verify_Eprod_domain(R, sols["prod"])
            entry["Eprod_domain_check"]={
                "predicted_size":ep["predicted_size"],
                "actual_size":ep["actual_size"],
                "equal":ep["equal"],
                "num_unital_mult_maps":len(ep["psis"]),
                "psis":ep["psis"],
            }
        out[R.name]=entry
        print(json.dumps(entry, indent=2))
    with open("certificates/census_small_rings.json","w") as fh:
        json.dump(out, fh, indent=2)
    # final strict assertions (deterministic exact checks)
    for name,e in out.items():
        assert e["xy_equals_yx"], name
        assert e["unit_endpoint_check_xy"]["equal"], name
        assert e["unit_endpoint_check_yx"]["equal"], name
        assert e["regular_endpoint_check_xy"]["equal"], name
        assert e["regular_endpoint_check_yx"]["equal"], name
        assert e["regular_endpoint_check_xy"]["predicted_subset_of_sol"], name
        assert e["regular_endpoint_check_yx"]["predicted_subset_of_sol"], name
        if name in ("F_3","F_4"):
            assert e["field_theorem_check_xy"]["equal"], name
            assert e["field_theorem_check_yx"]["equal"], name
            assert e["Eprod_domain_check"]["equal"], name
    print("ALL ASSERTIONS PASSED")

if __name__=="__main__":
    main()
