import time
from incidence_algebras import Algebra, incidence_struct, automorphisms_incidence, local_automorphisms

def poset_leq(n, covers):
    leq = [[i == j for j in range(n)] for i in range(n)]
    for u, v in covers:
        leq[u][v] = True
    changed = True
    while changed:
        changed = False
        for i in range(n):
            for j in range(n):
                if leq[i][j]:
                    continue
                for k in range(n):
                    if leq[i][k] and leq[k][j]:
                        leq[i][j] = True
                        changed = True
                        break
    return leq

def run(name, nv, covers, p, verbose=True):
    t0 = time.time()
    leq = poset_leq(nv, covers)
    struct, pairs, pos = incidence_struct(nv, lambda i,j: leq[i][j])
    A = Algebra(p, len(pairs), struct)
    # set one
    one = A.zero
    for i in range(nv):
        one = A.add[one][A.scalar[1][p ** pos[(i,i)]]]
    A.one = one
    autos = automorphisms_incidence(A, nv, pairs, pos, covers, leq)
    t1 = time.time()
    if verbose:
        print(f"{name} over F_{p}: dim={A.n}, size={A.qn}, Aut={len(autos)}")
    maps, basis, orbits = local_automorphisms(A, autos)
    t2 = time.time()
    aut_set = {tuple(f) for _, f in autos}
    nonaut = [f for f in maps if tuple(f) not in aut_set]
    if verbose:
        print(f"  local autos={len(maps)}, non-autos={len(nonaut)}, local/aut ratio={len(maps)/max(1,len(autos)):.3f}")
        print(f"  basis={basis}; orbit sizes={[len(orbits[b]) for b in basis]}")
    if nonaut:
        f = nonaut[0]
        cols = [f[A.p**i] for i in range(A.n)]
        print("  first nonauto columns:", cols)
    return A, autos, maps, nonaut

if __name__ == "__main__":
    # T2 = chain 2
    run("T2 (chain2)", 2, [(0,1)], 2)
    run("T2 (chain2)", 2, [(0,1)], 3)
    # F^3 antichain
    run("F^3 (antichain3)", 3, [], 2)
    # V poset: two minimal < top
    run("V-poset (0,1<2)", 3, [(0,2),(1,2)], 2)
    # Lambda poset: bottom < two maxima
    run("Lambda-poset (0<1,2)", 3, [(0,1),(0,2)], 2)
    # T3 over F2
    run("T3 (chain3)", 3, [(0,1),(1,2)], 2)
