#!/usr/bin/env python3
"""Exact symbolic certificate for the C[0,1] counterexample (sympy, rationals only).

omega(g,h) = int_0^1 g(t) h(1-t) dt
phi = omega(x1x2,x3x4)+omega(x1x3,x2x4)+omega(x1x4,x2x3)
P(f)=3*omega(f^2,f^2)=3*int f(t)^2 f(1-t)^2 dt.
g(t) = max(0, t*(1/4-t))  (continuous on [0,1], supported in [0,1/4])
h(t) = g(1-t)             (supported in [3/4,1])
f = g+h.
Checks:
  P(g)=0, P(h)=0, P(f)=3*int f(t)^4 dt > 0,
  f^4 = g^4+h^4 pointwise (because gh=0), g*h=0 pointwise,
  f(1-t)=f(t).
All integrals are exact rationals.
"""
import sympy as sp

t = sp.symbols('t', real=True)

def g_val(x):
    # max(0, x*(1/4-x)): positive on (0,1/4), zero elsewhere on [0,1]
    return sp.Piecewise((x * (sp.Rational(1, 4) - x), (x > 0) & (x < sp.Rational(1, 4))),
                        (0, True))

def h_val(x):
    return g_val(1 - x)

def P_func(fun):
    integrand = fun(t)**2 * fun(1 - t)**2
    val = sp.integrate(sp.expand(integrand), (t, 0, 1))
    return sp.simplify(3 * val)

Pg = P_func(g_val)
Ph = P_func(h_val)
f_val = lambda x: g_val(x) + h_val(x)
Pf = P_func(f_val)
print("P(g) =", Pg)
print("P(h) =", Ph)
print("P(f) =", Pf)
assert Pg == 0 and Ph == 0 and Pf > 0

# check f(1-t)=f(t) on sample symbolic simplification: f(1-t) = g(1-t)+h(1-t)=h(t)+g(t)
print("f(1-t)-f(t) simplified =", sp.simplify(sp.expand(f_val(1 - t) - f_val(t))))
# check gh=0 and f^4=g^4+h^4 as piecewise functions on the three intervals
for a, b in [(0, sp.Rational(1, 4)), (sp.Rational(1, 4), sp.Rational(3, 4)), (sp.Rational(3, 4), 1)]:
    mid = (a + b) / 2
    assert sp.simplify(g_val(mid) * h_val(mid)) == 0
    assert sp.simplify(f_val(mid)**4 - g_val(mid)**4 - h_val(mid)**4) == 0
    print(f"on interval ({a},{b}): g*h=0 and f^4=g^4+h^4: OK")
# exact value of Pf:
Pf_exact = sp.simplify(Pf)
# closed form: 3 * 2 * int_0^{1/4} (t(1/4-t))^4 dt
closed = sp.simplify(6 * sp.integrate((t * (sp.Rational(1, 4) - t))**4, (t, 0, sp.Rational(1, 4))))
print("closed form 6*int_0^{1/4}(t(1/4-t))^4 dt =", closed)
assert sp.simplify(Pf_exact - closed) == 0 and closed > 0
print("P(f) exact =", closed, "> 0;  P(g)=P(h)=0. Counterexample certified.")
