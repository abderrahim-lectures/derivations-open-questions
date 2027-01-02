#!/usr/bin/env python3
"""Exact exhaustive census of ALL additive maps T_2(F_2) -> T_2(F_2)
satisfying the mixed product equations E_xy, E_yx, E_prod.
T_2(F_2) is the 8-element noncommutative ring of upper triangular 2x2 matrices.
Every additive map is F_2-linear and determined by its values on the three
matrix units e11,e12,e22; there are 8^3 = 512 additive maps, so 512^2 = 262144
pairs are checked exhaustively and deterministically.
Also verifies the unit-endpoint parametrizations (Theorem A / Corollary)
on the relevant subsets and counts orbits under Aut(T_2(F_2)).
"""
import json

# Elements encoded as bits a + 2*b + 4*c for [[a,b],[0,c]], a,b,c in F_2.
Q = 8
ZERO = 0
ONE = 5            # [[1,0],[0,1]] = 1 + 4
BASIS = [1, 2, 4]  # e11, e12, e22

def add(x, y): return x ^ y
def mul(x, y):
    a = x & 1; b = (x >> 1) & 1; c = (x >> 2) & 1
    d = y & 1; e = (y >> 1) & 1; f = (y >> 2) & 1
    r0 = a & d
    r1 = (a & e) ^ (b & f)
    r2 = c & f
    return r0 | (r1 << 1) | (r2 << 2)

MUL = [[mul(x, y) for y in range(Q)] for x in range(Q)]

# sanity: associativity, distributivity, identity
for x in range(Q):
    assert mul(x, ONE) == x and mul(ONE, x) == x
for x in range(Q):
    for y in range(Q):
        for z in range(Q):
            assert mul(mul(x, y), z) == mul(x, mul(y, z))
            assert mul(x, add(y, z)) == add(mul(x, y), mul(x, z))
            assert mul(add(x, y), z) == add(mul(x, z), mul(y, z))

def elem_from_bits(img):
    """Extend a linear map given by images of BASIS [e11,e12,e22] to all elements."""
    tab = [0]*Q
    for x in range(Q):
        v = 0
        for i, b in enumerate(BASIS):
            if x & b:
                v ^= img[i]
        tab[x] = v
    return tuple(tab)

MAPS = []
IMGS = []
for a in range(Q):
    for b in range(Q):
        for c in range(Q):
            IMGS.append((a, b, c))
            MAPS.append(elem_from_bits((a, b, c)))
assert len(MAPS) == 512

def enumerate_solutions(problem):
    sols = []
    for fi, f in enumerate(MAPS):
        F = f[ONE]
        for gi, g in enumerate(MAPS):
            ok = True
            if problem == "xy":
                # f(x)g(y) = h(xy), h(y)=F g(y)  <=> f(x)g(y)=F g(xy)
                for x in BASIS:
                    fx = f[x]
                    for y in BASIS:
                        if MUL[fx][g[y]] != MUL[F][g[MUL[x][y]]]:
                            ok = False; break
                    if not ok: break
            elif problem == "yx":
                for x in BASIS:
                    fx = f[x]
                    for y in BASIS:
                        if MUL[fx][g[y]] != MUL[F][g[MUL[y][x]]]:
                            ok = False; break
                    if not ok: break
            elif problem == "prod":
                for x in BASIS:
                    fx = f[x]
                    for y in BASIS:
                        if MUL[fx][g[y]] != f[MUL[x][y]]:
                            ok = False; break
                    if not ok: break
            if ok:
                sols.append((fi, gi))
    return sols

UNITS = [u for u in range(Q) if any(MUL[u][v] == ONE and MUL[v][u] == ONE for v in range(Q))]
assert len(UNITS) == 2

def is_unital_mult(psi, anti=False):
    if psi[ONE] != ONE:
        return False
    for x in range(Q):
        for y in range(Q):
            lhs = psi[MUL[x][y]]
            rhs = MUL[psi[y]][psi[x]] if anti else MUL[psi[x]][psi[y]]
            if lhs != rhs:
                return False
    return True

UNITAL_MULT = [i for i, psi in enumerate(MAPS) if is_unital_mult(psi, False)]
UNITAL_ANTI = [i for i, psi in enumerate(MAPS) if is_unital_mult(psi, True)]

def verify_regular_endpoint(sols, anti=False):
    """Theorem A+: solutions with F=f(1) or G=g(1) a unit equal
    {f=F a, g=a G : a(1)=1 additive, F or G unit, F D(x,y) G=0},
    where D(x,y)=a(x)a(y)-a(x y) for E_xy and a(x)a(y)-a(y x) for E_yx."""
    predicted=set()
    for ai, a in enumerate(MAPS):
        if a[ONE] != ONE:
            continue
        for F in range(Q):
            for G in range(Q):
                if not (F in UNITS or G in UNITS):
                    continue
                ok=True
                for x in BASIS:
                    for y in BASIS:
                        prod = MUL[y][x] if anti else MUL[x][y]
                        D = add(MUL[a[x]][a[y]], a[prod])  # char 2: subtraction = addition
                        if MUL[MUL[F][D]][G] != 0:
                            ok=False; break
                    if not ok: break
                if ok:
                    f=tuple(MUL[F][a[x]] for x in range(Q))
                    g=tuple(MUL[a[x]][G] for x in range(Q))
                    predicted.add((MAPS.index(f), MAPS.index(g)))
    actual={(fi,gi) for fi,gi in sols if MAPS[fi][ONE] in UNITS or MAPS[gi][ONE] in UNITS}
    return {"predicted":len(predicted), "actual":len(actual),
            "equal":predicted==actual,
            "predicted_subset_of_solutions":predicted.issubset(set(sols))}

def verify_unit_endpoint(sols, anti=False):
    """Check solutions with F=f(1), G=g(1) both units equal
       {f=F psi, g=psi G} with F,G units and psi unital mult (or anti)."""
    psis = UNITAL_ANTI if anti else UNITAL_MULT
    predicted = set()
    for F in UNITS:
        for G in UNITS:
            for pi in psis:
                psi = MAPS[pi]
                f = tuple(MUL[F][psi[x]] for x in range(Q))
                g = tuple(MUL[psi[x]][G] for x in range(Q))
                # find indices
                predicted.add((MAPS.index(f), MAPS.index(g)))
    actual = set()
    for fi, gi in sols:
        if MAPS[fi][ONE] in UNITS and MAPS[gi][ONE] in UNITS:
            actual.add((fi, gi))
    # also every predicted pair must actually be in sols
    solset = set(sols)
    return {
        "num_unital_multiplicative": len(UNITAL_MULT),
        "num_unital_antimultiplicative": len(UNITAL_ANTI),
        "predicted": len(predicted),
        "actual": len(actual),
        "equal": predicted == actual,
        "predicted_subset_of_solutions": predicted.issubset(solset),
    }

def verify_Eprod_regular(sols):
    """For E_prod f(x)g(y)=f(xy):
    (a) subset with f(1) unit equals {f=F psi, g=psi, psi unital mult, F unit};
    (b) subset with g(1)=1 is described exactly by the normal form
        f(x)=F g(x), g(1)=1, F[g(x)g(y)-g(xy)]=0 for all x,y;
        for F=0 every g with g(1)=1 occurs (64), and for F a unit g must be
        unital multiplicative; singular nonzero F gives extra twisted solutions.
    Returns exact per-F counts and equality checks for the normal form.
    """
    pred_Funit = set()
    for F in UNITS:
        for pi in UNITAL_MULT:
            psi = MAPS[pi]
            f = tuple(MUL[F][psi[x]] for x in range(Q))
            pred_Funit.add((MAPS.index(f), pi))
    solset = set(sols)
    actual_Funit = {(fi, gi) for fi, gi in sols if MAPS[fi][ONE] in UNITS}
    # G=1 normal form: enumerate all additive pairs (f,g) with g(1)=1 and
    # f(x)=F g(x); check F(g(x)g(y)-g(xy))=0.
    NF_G1 = set()
    for gi, g in enumerate(MAPS):
        if g[ONE] != ONE:
            continue
        for F in range(Q):
            f = tuple(MUL[F][g[x]] for x in range(Q))
            fi = MAPS.index(f)
            ok = True
            for x in range(Q):
                for y in range(Q):
                    diff = add(MUL[g[x]][g[y]], g[MUL[x][y]])
                    if MUL[F][diff] != 0:
                        ok = False; break
                if not ok:
                    break
            if ok:
                NF_G1.add((fi, gi))
    actual_G1 = {(fi, gi) for fi, gi in sols if MAPS[gi][ONE] == ONE}
    # per-F breakdown for G=1
    byF = {}
    for fi, gi in sols:
        if MAPS[gi][ONE] == ONE:
            F = MAPS[fi][ONE]
            byF[F] = byF.get(F, 0) + 1
    # check f=0 (F=0) degenerate: all 512 g solve
    zero_idx = MAPS.index(tuple(0 for _ in range(Q)))
    deg_fzero = sum(1 for fi, gi in sols if fi == zero_idx)
    return {
        "F_unit_predicted": len(pred_Funit),
        "F_unit_actual": len(actual_Funit),
        "F_unit_equal": pred_Funit == actual_Funit,
        "G_one_normal_form_size": len(NF_G1),
        "G_one_actual_size": len(actual_G1),
        "G_one_normal_form_equal": NF_G1 == actual_G1,
        "G_one_by_F": {str(k): v for k, v in sorted(byF.items())},
        "G_one_F_zero_expected_all_g_with_g1": sum(1 for g in MAPS if g[ONE] == ONE),
        "degenerate_f_zero_count": deg_fzero,
    }

def ring_automorphisms():
    """All bijections of the 8-element ring preserving +, *, 1."""
    from itertools import permutations
    # unital ring automorphism: preserve ONE and multiplication on generating set?
    # brute force over images of a generating set is small; just check all permutations
    # filtering bijective additive (F2-linear) first: 512 maps, take bijective ones.
    autos = []
    for psi in MAPS:
        if psi[ONE] != ONE: continue
        if len(set(psi)) != Q: continue
        ok = True
        for x in range(Q):
            for y in range(Q):
                if psi[MUL[x][y]] != MUL[psi[x]][psi[y]]:
                    ok = False; break
            if not ok: break
        if ok:
            autos.append(psi)
    return autos

AUTOS = ring_automorphisms()

def orbit_count(sols, maps=MAPS):
    # automorphism group acts by precomposition: f -> f o sigma
    # build action on map indices
    seen = set(); orbits = 0
    solset = set(sols)
    for pair in sols:
        if pair in seen: continue
        orbits += 1
        fi, gi = pair
        f, g = MAPS[fi], MAPS[gi]
        for sig in AUTOS:
            fp = tuple(f[sig[x]] for x in range(Q))
            gp = tuple(g[sig[x]] for x in range(Q))
            seen.add((MAPS.index(fp), MAPS.index(gp)))
    return orbits

def main():
    out = {"ring": "T_2(F_2)", "num_elements": Q,
           "num_additive_maps": len(MAPS),
           "num_units": len(UNITS), "units": UNITS,
           "automorphism_count": len(AUTOS),
           "automorphisms": [list(a) for a in AUTOS],
           "unital_mult_indices": UNITAL_MULT,
           "unital_anti_indices": UNITAL_ANTI,
           }
    sols_by = {}
    for prob in ("xy", "yx", "prod"):
        sols = enumerate_solutions(prob)
        sols_by[prob] = sols
        out[prob] = {
            "count": len(sols),
            "orbits_under_Aut": orbit_count(sols),
        }
    out["unit_endpoint_xy"] = verify_unit_endpoint(sols_by["xy"], anti=False)
    out["unit_endpoint_yx"] = verify_unit_endpoint(sols_by["yx"], anti=True)
    out["regular_endpoint_xy"] = verify_regular_endpoint(sols_by["xy"], anti=False)
    out["regular_endpoint_yx"] = verify_regular_endpoint(sols_by["yx"], anti=True)
    out["Eprod_regular"] = verify_Eprod_regular(sols_by["prod"])
    print(json.dumps(out, indent=2))
    with open("certificates/census_T2F2.json", "w") as fh:
        json.dump(out, fh, indent=2)
    assert out["unit_endpoint_xy"]["equal"]
    assert out["unit_endpoint_xy"]["predicted_subset_of_solutions"]
    assert out["unit_endpoint_yx"]["equal"]
    assert out["unit_endpoint_yx"]["predicted_subset_of_solutions"]
    assert out["regular_endpoint_xy"]["equal"]
    assert out["regular_endpoint_xy"]["predicted_subset_of_solutions"]
    assert out["regular_endpoint_yx"]["equal"]
    assert out["regular_endpoint_yx"]["predicted_subset_of_solutions"]
    assert out["Eprod_regular"]["F_unit_equal"]
    assert out["Eprod_regular"]["G_one_normal_form_equal"]
    assert out["Eprod_regular"]["degenerate_f_zero_count"] == 512
    assert out["Eprod_regular"]["G_one_by_F"]["0"] == out["Eprod_regular"]["G_one_F_zero_expected_all_g_with_g1"]
    print("ALL ASSERTIONS PASSED")

if __name__ == "__main__":
    main()
