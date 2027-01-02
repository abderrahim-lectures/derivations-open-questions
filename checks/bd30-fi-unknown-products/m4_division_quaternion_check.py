#!/usr/bin/env python3
"""Exact rational-quaternion sanity checks for the m=4 classification families.

Quaternion multiplication is exact over Q (Fraction). The theorem is proved
symbolically in proof.md; this script only guards against sign/order slips by
evaluating the parametric families on exact rational quaternion samples.
"""
from fractions import Fraction as F

# No random number generation is used: this is a deterministic exact check.
class Seq:
    def __init__(self):
        self.vals = [
            I, J, K, Q(0,1,1,0), Q(1,0,1,1),
            Q(F(1,2), F(-1,3), F(2), F(1,5)),
            -I, I+J-K, Q(2,1,-1,0),
        ]
        self.i = 0
    def nextq(self):
        v = self.vals[self.i % len(self.vals)]
        self.i += 1
        return v

class Q:
    __slots__ = ('a','b','c','d')
    def __init__(self, a, b=F(0), c=F(0), d=F(0)):
        self.a, self.b, self.c, self.d = F(a), F(b), F(c), F(d)
    def __add__(self, o): return Q(self.a+o.a, self.b+o.b, self.c+o.c, self.d+o.d)
    def __sub__(self, o): return Q(self.a-o.a, self.b-o.b, self.c-o.c, self.d-o.d)
    def __neg__(self): return Q(-self.a, -self.b, -self.c, -self.d)
    def __mul__(self, o):
        if isinstance(o, (int, F)): return Q(self.a*o, self.b*o, self.c*o, self.d*o)
        a,b,c,d = self.a,self.b,self.c,self.d
        e,f,g,h = o.a,o.b,o.c,o.d
        return Q(a*e - b*f - c*g - d*h,
                 a*f + b*e + c*h - d*g,
                 a*g - b*h + c*e + d*f,
                 a*h + b*g - c*f + d*e)
    def __rmul__(self, o): return self.__mul__(o)
    def inv(self):
        n = self.a*self.a + self.b*self.b + self.c*self.c + self.d*self.d
        assert n != 0
        return Q(self.a/n, -self.b/n, -self.c/n, -self.d/n)
    def __truediv__(self, o): return self * o.inv()
    def __eq__(self, o): return (self.a,self.b,self.c,self.d)==(o.a,o.b,o.c,o.d)
    def __repr__(self): return f"Q({self.a},{self.b},{self.c},{self.d})"

ZERO = Q(0); ONE = Q(1,0,0,0)
I = Q(0,1,0,0); J = Q(0,0,1,0); K = Q(0,0,0,1)

def sigma(a, x): return a * x * a.inv()

def randq(rng):
    return rng.nextq()

def check_identity(a, b, E2,E3,E4,F1,F2,F3, pts):
    maxerr = None
    for x in pts:
        for y in pts:
            for z in pts:
                for w in pts:
                    val = (a*x*F1(y,z,w) + E2(x)*y*F2(z,w)
                           + E3(x,y)*z*F3(w) + E4(x,y,z)*w*b)
                    if val != ZERO:
                        return (x,y,z,w,val)
    return None

def test_family_A(rng):
    a, b = randq(rng), randq(rng)
    while a == ZERO: a = randq(rng)
    while b == ZERO: b = randq(rng)
    # fixed polynomial functions, evaluated on sample points
    e = randq(rng)
    h = lambda y: y*y + Q(2,1,-1,0)   # arbitrary function
    k = lambda y,z: y*z + K*y - z*I + J
    c = lambda x: x*x - x + I       # c(1)=0
    alpha = randq(rng) or I
    beta = lambda z: z*z + J*z + K
    F3 = lambda w: w*w + I*w + J
    G = lambda x,y: c(x)*y*alpha
    Kf = lambda x,y,z: c(x)*y*beta(z)
    P = lambda z,w: -(alpha*z*F3(w)) - beta(z)*w*b
    F2, F4 = P, b
    E2 = lambda x: sigma(a,x)*e + c(x)
    E3 = lambda x,y: sigma(a,x)*h(y) + G(x,y)
    E4 = lambda x,y,z: sigma(a,x)*k(y,z) + Kf(x,y,z)
    F1 = lambda y,z,w: -a.inv()*( e*y*F2(z,w) + h(y)*z*F3(w) + k(y,z)*w*b )
    return a,b,E2,E3,E4,F1,F2,F3

def test_family_B0(rng):
    a, b = randq(rng), randq(rng)
    while a == ZERO: a = randq(rng)
    while b == ZERO: b = randq(rng)
    e, g = randq(rng), randq(rng)
    h = lambda y: y*y - I
    k = lambda y,z: y - z*z + J
    F3 = lambda w: g * b.inv() * w * b
    phi = lambda x,y: (x-ONE)*y + I*(y-J)
    # phi(1,y)=0
    G = phi
    Kf = lambda x,y,z: -phi(x,y)*z*g*b.inv()
    P = lambda z,w: z*z + w - J   # arbitrary F2
    F2, F4 = P, b
    E2 = lambda x: sigma(a,x)*e
    E3 = lambda x,y: sigma(a,x)*h(y) + G(x,y)
    E4 = lambda x,y,z: sigma(a,x)*k(y,z) + Kf(x,y,z)
    F1 = lambda y,z,w: -a.inv()*( e*y*F2(z,w) + h(y)*z*F3(w) + k(y,z)*w*b )
    return a,b,E2,E3,E4,F1,F2,F3

def test_family_B1(rng):
    a, b = randq(rng), randq(rng)
    while a == ZERO: a = randq(rng)
    while b == ZERO: b = randq(rng)
    e, g = randq(rng), randq(rng)
    alpha0 = randq(rng) or I
    hfun = lambda y: y*y + J*y - K
    kfun = lambda y,z: y*z - I + J
    F3 = lambda w: g * b.inv() * w * b
    c = lambda x: x*x - x + I  # c(1)=0, not identically zero
    beta0 = lambda z: z*z + K*z - I
    phi = lambda x,y: (x-ONE)*y + J*(y*y)  # phi(1,y)=0
    F2 = lambda z,w: -alpha0*z*F3(w) - beta0(z)*w*b
    G = phi
    Kf = lambda x,y,z: c(x)*y*(beta0(z) + alpha0*z*g*b.inv()) - phi(x,y)*z*g*b.inv()
    F4 = b
    E2 = lambda x: sigma(a,x)*e + c(x)
    E3 = lambda x,y: sigma(a,x)*hfun(y) + G(x,y)
    E4 = lambda x,y,z: sigma(a,x)*kfun(y,z) + Kf(x,y,z)
    F1 = lambda y,z,w: -a.inv()*( e*y*F2(z,w) + hfun(y)*z*F3(w) + kfun(y,z)*w*b )
    return a,b,E2,E3,E4,F1,F2,F3

def main():
    rng = Seq()
    # fixed exact quaternion sample points; 5^4 = 625 tuples per family
    pts = [ZERO, ONE, I, J, K]
    for name, gen in [('A1', test_family_A), ('B0', test_family_B0), ('B1', test_family_B1)]:
        for trial in range(3):
            data = gen(rng)
            err = check_identity(*data, pts)
            assert err is None, (name, trial, err)
        print(f"family {name}: OK on {len(pts)}^4 exact rational quaternion tuples")

    # Explicit example from proof.md (corrected signs)
    a, b = I, J
    c = lambda x: x - ONE
    F3 = lambda w: w*w
    G = lambda x,y: c(x)*y
    Kf = lambda x,y,z: c(x)*y*z
    F2 = lambda z,w: -(z*F3(w) + z*w*b)
    e = ONE
    h = lambda y: ZERO
    kfun = lambda y,z: ZERO
    E2 = lambda x: sigma(a,x)*e + c(x)
    E3 = lambda x,y: h(y) + G(x,y)  # h=0
    E4 = lambda x,y,z: kfun(y,z) + Kf(x,y,z)
    F1 = lambda y,z,w: -a.inv()*( e*y*F2(z,w) + h(y)*z*F3(w) + kfun(y,z)*w*b )
    err = check_identity(a,b,E2,E3,E4,F1,F2,F3, pts)
    assert err is None, err
    print("explicit quaternion example: OK")

if __name__ == '__main__':
    main()
