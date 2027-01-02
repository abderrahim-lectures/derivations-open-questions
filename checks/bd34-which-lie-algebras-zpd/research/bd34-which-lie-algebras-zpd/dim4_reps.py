"""Four-dimensional Lie algebra representatives from the classification.

List L1..L9, N1..N4, gl2 from W. Liu & G.-S. Zhou, arXiv:2506.15179 (restatement
of de Graaf's classification over algebraically closed fields), and the
characteristic-2 additions W1, W2, N5.  Rational parameters are substituted for
one-parameter families for exploratory tests.
"""
from fractions import Fraction
from zpd_core import Field, LieAlgebra


def from_relations(F, n, rels, name='L'):
    """rels: list (i, j, coeff_vector) meaning [e_i, e_j] = coeff_vector."""
    z = F.zero()
    B = [[[z for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for i, j, vec in rels:
        v = [x for x in vec]
        B[i][j] = v
        B[j][i] = [F.neg(x) for x in v]
    return LieAlgebra(F, n, B, name)


def build_dim4(F, xi=Fraction(2), eta=Fraction(3)):
    """Return dict name -> LieAlgebra over Field F.

    xi, eta are field elements (must be created via F.add etc. by caller if mod p).
    """
    reps = {}
    z = F.zero(); o = F.one()

    def vec(*entries):
        return list(entries)

    # L1 abelian
    reps['L1'] = from_relations(F, 4, [], 'L1')
    # L2 [w,x]=y ; indices x=0,y=1,z=2,w=3
    reps['L2'] = from_relations(F, 4, [(3, 0, [z, o, z, z])], 'L2')
    # L3 [w,x]=y, [w,y]=z
    reps['L3'] = from_relations(F, 4, [(3, 0, [z, o, z, z]), (3, 1, [z, z, o, z])], 'L3')
    # L4 [w,x]=x
    reps['L4'] = from_relations(F, 4, [(3, 0, [o, z, z, z])], 'L4')
    # L5(xi) [w,x]=x, [w,y]=xi y
    reps['L5'] = from_relations(F, 4, [(3, 0, [o, z, z, z]), (3, 1, [z, xi, z, z])], 'L5')
    # L6(xi,eta) [w,x]=x, [w,y]=xi y, [w,z]=eta z
    reps['L6'] = from_relations(F, 4, [(3, 0, [o, z, z, z]), (3, 1, [z, xi, z, z]),
                                        (3, 2, [z, z, eta, z])], 'L6')
    # L7 [w,x]=y, [w,z]=z
    reps['L7'] = from_relations(F, 4, [(3, 0, [z, o, z, z]), (3, 2, [z, z, o, z])], 'L7')
    # L8(xi) [w,x]=x+y, [w,y]=y, [w,z]=xi z
    reps['L8'] = from_relations(F, 4, [(3, 0, [o, o, z, z]), (3, 1, [z, o, z, z]),
                                        (3, 2, [z, z, xi, z])], 'L8')
    # L9 [w,x]=x+y, [w,y]=y, [w,z]=x+z
    reps['L9'] = from_relations(F, 4, [(3, 0, [o, o, z, z]), (3, 1, [z, o, z, z]),
                                        (3, 2, [o, z, o, z])], 'L9')

    # N1 [y,x]=x, [w,z]=z ; indices x=0,y=1,z=2,w=3
    reps['N1'] = from_relations(F, 4, [(1, 0, [o, z, z, z]), (3, 2, [z, z, o, z])], 'N1')
    # N2 [z,x]=y, [w,x]=x, [w,y]=2y, [w,z]=z
    two = F.add(o, o)
    reps['N2'] = from_relations(F, 4, [(2, 0, [z, o, z, z]), (3, 0, [o, z, z, z]),
                                        (3, 1, [z, two, z, z]), (3, 2, [z, z, o, z])], 'N2')
    # N3(xi): [z,x]=y, [w,x]=x+xi z, [w,y]=y, [w,z]=x
    reps['N3'] = from_relations(F, 4, [(2, 0, [z, o, z, z]), (3, 0, [o, z, xi, z]),
                                        (3, 1, [z, o, z, z]), (3, 2, [o, z, z, z])], 'N3')
    # N4: [z,x]=y, [w,x]=z, [w,z]=x
    reps['N4'] = from_relations(F, 4, [(2, 0, [z, o, z, z]), (3, 0, [z, z, o, z]),
                                        (3, 2, [o, z, z, z])], 'N4')
    # gl2: [y,x]=-z, [z,x]=2x, [z,y]=-2y ; w central
    reps['gl2'] = from_relations(F, 4, [(1, 0, [z, z, F.neg(o), z]),
                                         (2, 0, [two, z, z, z]),
                                         (2, 1, [z, F.neg(two), z, z])], 'gl2')
    return reps


def char2_additions(F):
    z = F.zero(); o = F.one(); two = F.add(o, o)  # two = 0 in char 2
    reps = {}
    # W1: [y,x]=x, [z,x]=y, [z,y]=z ; w central? relations list 4 gens x,y,z,w
    reps['W1_char2'] = from_relations(F, 4, [(1, 0, [o, z, z, z]),
                                              (2, 0, [z, o, z, z]),
                                              (2, 1, [z, z, o, z])], 'W1')
    # W2: same + [w,x]=z
    reps['W2_char2'] = from_relations(F, 4, [(1, 0, [o, z, z, z]),
                                              (2, 0, [z, o, z, z]),
                                              (2, 1, [z, z, o, z]),
                                              (3, 0, [z, z, o, z])], 'W2')
    # N5: [z,x]=y, [z,y]=x, [w,x]=x, [w,z]=z (p=2)
    reps['N5_char2'] = from_relations(F, 4, [(2, 0, [z, o, z, z]),
                                              (2, 1, [o, z, z, z]),
                                              (3, 0, [o, z, z, z]),
                                              (3, 2, [z, z, o, z])], 'N5')
    return reps


if __name__ == '__main__':
    F = Field('Q')
    reps = build_dim4(F, xi=Fraction(2), eta=Fraction(3))
    for name, L in reps.items():
        ok, msg = L.check_lie()
        if not ok:
            print(name, 'NOT LIE', msg)
            continue
        zpd, stats = L.is_zpd()
        print(f"{name:5s} zpd={zpd} dimM={stats['dim_M']} dimK={stats['dim_spanK']} dimDer={stats['dim_bracket_image']}")
        if not zpd:
            c, v, val = L.witness_non_zpd()
            print('      witness c=', [str(t) for t in c], 'v=', [str(t) for t in v], 'val=', val)
