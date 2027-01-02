# Prime Clifford field

Theorem. Let F be a field of characteristic not 2 and d a nonsquare in F^*. Let A=F[t]/(t^2-d), graded by A_0=F and A_1=Ft. Then A is a field, Z(A)=A, Z_s(A)=F. A linear map f:A->A is 1-supercommuting iff f(A) is contained in F; every linear map is k-supercommuting for every k>=2.

Proof. Write f(1)=u0+v0 t and f(t)=u1+v1 t. For x=a+bt, f(x)=(a u0+b u1)+(a v0+b v1)t. For x in A, [f(x),x]_s = 2 d b (a v0+b v1), because only the odd-odd component of the supercommutator can be nonzero. This vanishes for all a,b iff v0=v1=0, i.e. iff f(A) is contained in F=Z_s(A). The first bracket is an even scalar and is supercentral, so the second and all higher iterated brackets vanish identically.
