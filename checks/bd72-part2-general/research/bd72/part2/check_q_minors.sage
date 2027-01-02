from sage.all import *
P = PolynomialRing(QQ, names=('r','s','t','u','v'))
r,s,t,u,v = P.gens()
w = -(r+s+t+u+v)
C = Matrix(P,12,4,[
 -2*(r+t), -(s+u), 0, 0,
 -2*(s+v), s+t+u+v, 0, 0,
 -r, -(t+u), -(s+v), -r,
 -s, r+s+t+u, -(r+t), -s,
 2*(r+s+t+v), -(t+v), 0, 0,
 -t, -(r+s), r+s+t+v, -t,
 -v, -(r+s), r+s+t+v, -v,
 0, 0, -(t+v), -2*(r+s),
 -u, r+s+t+u, -(r+t), -u,
 -w, -(t+u), -(s+v), -w,
 0, 0, s+t+u+v, -2*(t+u),
 0, 0, -(s+u), 2*(r+s+t+u)
])
Q = r*s+r*t+r*u+r*v+s**2+s*t+s*u+s*v+t**2+t*u+t*v+u*v
cof=[]; consts=[]; nz=0
import itertools
for sub in itertools.combinations(range(12),4):
    d = C[list(sub), :].det()
    if d != 0:
        nz += 1
        q, rem = d.quo_rem(Q)
        assert rem == 0, (sub,rem)
        cof.append(q)
        if q in QQ:
            consts.append((sub,q))
print('nz',nz,'const',consts[:5],'nconst',len(consts))
assert nz == 459
J = P.ideal(cof)
print('Q in J computing...')
# membership
assert Q in J
print('Q in J', Q in J)
# try groebner
G = J.groebner_basis()
assert len(G) == 11
for g in G:
    for exps, coeff in g.dict().items():
        den = coeff.denominator()
        assert (den & (den - 1)) == 0, (g, coeff)  # only powers of 2
print('GB size', len(G), '(all coefficient denominators powers of 2)')
print("Q in cofactor ideal and all minors divisible by Q")
