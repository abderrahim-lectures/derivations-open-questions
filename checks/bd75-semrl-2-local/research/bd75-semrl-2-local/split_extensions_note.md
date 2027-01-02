# One-dimensional split extensions: 2-local derivations

Let F be any field, V nonzero an abelian Lie algebra over F, T in End_F(V), and L = F e \ltimes_T V with [e,v]=Tv, [V,V]=0. No characteristic assumption.

## Derivations and universal counterexample

For D in Der(L), write D(e)=a e+u and d=D|_V. Then dT-Td=aT. Conversely every such (a,u,d) gives a derivation D(e)=a e+u, D(v)=d(v).

Define Delta_L(a e+v)=0 if a=0, and =v if a !=0. For pairs:
- a,b !=0: D(e)=0, D|_V=id_V is a derivation and matches.
- a !=0,b=0: D(e)=v/a, D|_V=0 matches.
- swap or a=b=0 trivial.
Non-derivation: Delta_L(e+v)=v !=0=Delta_L(e)+Delta_L(v), in every characteristic.

Thus every L=Fe\ltimes_T V with V!=0 over any field has a 2-local derivation that is not a derivation. Taking T=M_t on F[t] gives the thin counterexample.

## Conditional structure theorem

If after subtracting a derivation D0 we have Delta'(e)=0 and Delta'(V)=0, define phi(a)=Delta'(e+a). Then Delta'(lambda e+v)=lambda phi(v/lambda), and for a,b in V there is c in C(T) with phi(a)-phi(b)=c(a-b). Conversely every phi with this property and phi(0)=0 yields a 2-local derivation. For T=M_t on F[t], C(T) consists of multiplications by polynomials, so the condition is (a-b)|(phi(a)-phi(b)). Polynomials phi(v)=sum_{k>=1} R_k(t)v^k all work; phi(v)=v^2 is nonlinear.
