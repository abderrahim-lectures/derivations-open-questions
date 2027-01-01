"""Exact zpd / zJpd deciders for finite-dimensional associative algebras over F_p.

No floating point, no randomness. All arithmetic in F_p.
"""
from itertools import product

def modinv(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError
    return pow(a, p - 2, p)

def rref(rows, p, ncols=None):
    """Return (rref rows, pivot columns). rows: list of lists over F_p."""
    rows = [list(r) for r in rows]
    if not rows:
        return [], []
    if ncols is None:
        ncols = len(rows[0])
    pivots = []
    r = 0
    for c in range(ncols):
        # find pivot
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = modinv(rows[r][c], p)
        rows[r] = [(v * inv) % p for v in rows[r]]
        pr = rows[r]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                f = rows[i][c] % p
                rowi = rows[i]
                rows[i] = [(rowi[j] - f * pr[j]) % p for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    # drop zero rows below rank
    rows = [row for row in rows if any(v % p for v in row)]
    return rows, pivots

def rank_mat(rows, p):
    return len(rref(rows, p)[1])

def nullspace_basis(M, p):
    """M is a list of rows (m x n) over F_p (map y -> M y). Return basis of {y: M y=0}."""
    if not M:
        return []
    m = len(M); n = len(M[0])
    R, piv = rref(M, p, n)
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for ri, pc in enumerate(piv):
            v[pc] = (-R[ri][f]) % p
        basis.append(v)
    return basis

class Algebra:
    def __init__(self, p, mult, name="A"):
        # mult[i][j] = list length n of coefficients
        self.p = p
        self.n = len(mult)
        self.mult = [[[x % p for x in v] for v in row] for row in mult]
        self.name = name
        # sanity: structure constants format
        for i in range(self.n):
            assert len(self.mult[i]) == self.n
            for j in range(self.n):
                assert len(self.mult[i][j]) == self.n

    def mul_coords(self, x, y):
        p = self.p; n = self.n
        out = [0] * n
        for i in range(n):
            xi = x[i] % p
            if not xi: continue
            Mi = self.mult[i]
            for j in range(n):
                yj = y[j] % p
                if not yj: continue
                v = Mi[j]
                c = (xi * yj) % p
                for k in range(n):
                    if v[k]:
                        out[k] = (out[k] + c * v[k]) % p
        return out

    def product_columns(self, jordan=False):
        """Return columns f(e_i,e_j) as list of n^2 vectors in F_p^n indexed i*n+j."""
        p = self.p; n = self.n
        cols = []
        for i in range(n):
            for j in range(n):
                a = self.mult[i][j]
                if jordan:
                    b = self.mult[j][i]
                    a = [(a[k] + b[k]) % p for k in range(n)]
                cols.append(a)
        return cols

    def decide(self, jordan=False, brute=False, verbose=False):
        p = self.p; n = self.n; nn = n * n
        cols = self.product_columns(jordan=jordan)
        # image rank: columns as rows for rank
        rows_for_rank = [[cols[c][k] for c in range(nn)] for k in range(n)]
        rank_im = rank_mat(rows_for_rank, p)
        # build U = span{x tensor y : f(x,y)=0}
        U = {}  # pivot -> reduced vector
        def add_vec(v):
            v = [z % p for z in v]
            while True:
                piv = next((i for i, z in enumerate(v) if z), None)
                if piv is None:
                    return
                if piv in U:
                    b = U[piv]
                    f = v[piv]
                    # b[piv] = 1
                    v = [(v[t] - f * b[t]) % p for t in range(nn)]
                else:
                    inv = modinv(v[piv], p)
                    U[piv] = [(z * inv) % p for z in v]
                    return
        # precompute f(e_i, e_j) columns as arrays
        # f(x,e_j) = sum_i x_i cols[i*n+j]
        # iterate x in F_p^n lexicographic
        for x in product(range(p), repeat=n):
            if not any(x):
                continue  # x=0 gives no new tensors
            # M rows k, columns j: sum_i x_i cols[i*n+j][k]
            M = [[0] * n for _ in range(n)]
            for i in range(n):
                xi = x[i]
                if not xi: continue
                base = i * n
                for j in range(n):
                    col = cols[base + j]
                    for k in range(n):
                        if col[k]:
                            M[k][j] = (M[k][j] + xi * col[k]) % p
            ker = nullspace_basis(M, p)
            for y in ker:
                v = [0] * nn
                for i in range(n):
                    xi = x[i]
                    if not xi: continue
                    base = i * n
                    for j in range(n):
                        if y[j]:
                            v[base + j] = (xi * y[j]) % p
                add_vec(v)
        dimU = len(U)
        need = nn - rank_im
        ok = (dimU == need)
        res = dict(jordan=jordan, n=n, p=p, dim_image=rank_im, dim_ker=need,
                   dim_U=dimU, ok=ok, gap=need - dimU)
        if brute:
            # brute force span over all pairs (x,y) with f(x,y)=0
            Ub = {}
            def addb(v):
                v = [z % p for z in v]
                while True:
                    piv = next((i for i, z in enumerate(v) if z), None)
                    if piv is None: return
                    if piv in Ub:
                        b = Ub[piv]; f = v[piv]
                        v = [(v[t] - f * b[t]) % p for t in range(nn)]
                    else:
                        inv = modinv(v[piv], p)
                        Ub[piv] = [(z * inv) % p for z in v]; return
            # precompute f(x,e_j)
            vecs = list(product(range(p), repeat=n))
            for x in vecs:
                for y in vecs:
                    fy = [(sum(x[i] * (cols[i*n+j][k] if not jordan else cols[i*n+j][k]) for i in range(n))) for k in range(n)]
                    # easier use mul_coords
                    pass
            # use mul_coords pairwise (slower but exact)
            for x in vecs:
                for y in vecs:
                    if jordan:
                        xy = self.mul_coords(x, y); yx = self.mul_coords(y, x)
                        fv = [(xy[k] + yx[k]) % p for k in range(n)]
                    else:
                        fv = self.mul_coords(x, y)
                    if not any(fv):
                        v = [x[i] * y[j] % p for i in range(n) for j in range(n)]
                        addb(v)
            res['brute_dim_U'] = len(Ub)
            res['brute_ok'] = (len(Ub) == need == dimU)
        if verbose:
            print(res)
        return res

    def witness(self, jordan=False):
        """If not zpd/zJpd, return explicit (phi, t): phi a bilinear functional (n x n matrix)
        vanishing on computed zero-pair span U, and tensor t in ker mu with phi(t)!=0.
        Returns None if property holds."""
        p = self.p; n = self.n; nn = n * n
        cols = self.product_columns(jordan=jordan)
        # recompute basis of U (rows)
        # vectorized same as decide
        Urows = []
        def add_vec(v):
            v = [z % p for z in v]
            while True:
                piv = next((i for i, z in enumerate(v) if z), None)
                if piv is None: return
                for b in Urows:
                    bp = next(i for i,z in enumerate(b) if z)
                    if piv == bp:
                        f = v[piv]
                        v = [(v[t] - f * b[t]) % p for t in range(nn)]
                        break
                else:
                    inv = modinv(v[piv], p)
                    Urows.append([(z * inv) % p for z in v]); return
        for x in product(range(p), repeat=n):
            if not any(x): continue
            M = [[0] * n for _ in range(n)]
            for i in range(n):
                xi = x[i]
                if not xi: continue
                base = i*n
                for j in range(n):
                    col = cols[base+j]
                    for k in range(n):
                        if col[k]:
                            M[k][j] = (M[k][j] + xi*col[k]) % p
            ker = nullspace_basis(M, p)
            for y in ker:
                v = [0]*nn
                for i in range(n):
                    xi = x[i]
                    if not xi: continue
                    base = i*n
                    for j in range(n):
                        if y[j]: v[base+j] = (xi*y[j]) % p
                add_vec(v)
        need = nn - rank_mat([[cols[c][k] for c in range(nn)] for k in range(n)], p)
        if len(Urows) == need:
            return None
        # find phi in U^perp not in rowspace(F) where F columns? F is n x nn matrix with F[k][c]=cols[c][k].
        # phi is length nn vector; constraints Urow . phi = 0.
        # compute nullspace of Urows (as matrix len(Urows) x nn) => basis of U^perp
        Nsp = nullspace_basis(Urows, p) if Urows else [[1 if i==j else 0 for j in range(nn)] for i in range(nn)]
        # rowspace of F: rows length nn: for k in range(n): [cols[c][k] for c]
        Frows = [[cols[c][k] for c in range(nn)] for k in range(n)]
        # Need phi in span(Nsp) with phi not in span(Frows).
        # Compute quotient: reduce each Nsp vector against Frows; find combination nonzero mod Frows.
        # Since U^perp strictly contains rowspace F, some basis vector of Nsp is outside rowspace F? Not necessarily each, but at least one is.
        # Build stacked Frows then test rank(Frows+[phi]) > rank(Frows).
        rkF = rank_mat(Frows, p)
        phi = None
        for v in Nsp:
            if rank_mat(Frows + [v], p) > rkF:
                phi = v; break
        if phi is None:
            # try sums pair? Actually if all basis in span then whole in span contradiction. but be safe
            raise RuntimeError("no phi found")
        # find t in ker(F) with phi.t != 0: matrix F has n rows x nn cols; nullspace of F (n x nn)
        Fmat = Frows
        K = nullspace_basis(Fmat, p)
        t = None
        val = None
        for v in K:
            s = sum(v[c] * phi[c] for c in range(nn)) % p
            if s:
                t = v; val = s; break
        if t is None:
            raise RuntimeError("phi outside rowspace but vanishes on ker? impossible")
        return dict(phi=[phi[i*n:(i+1)*n] for i in range(n)], t=t, phi_t=val,
                    dim_U=len(Urows), dim_ker=need, rank_F=rkF)

    def is_zpd(self, **kw):
        return self.decide(jordan=False, **kw)['ok']

    def is_zjpd(self, **kw):
        return self.decide(jordan=True, **kw)['ok']

    def sym_zjpd(self):
        """Decide whether A is symmetrically zJpd: every symmetric bilinear phi vanishing on
        x o y = 0 is of the form tau(x o y). Exact linear algebra over F_p."""
        p=self.p; n=self.n
        cols=self.product_columns(jordan=True)
        rows_im=[[cols[c][k] for c in range(n*n)] for k in range(n)]
        rank_im=rank_mat(rows_im,p)
        # coordinates of symmetric bilinear forms: (i,j) i<=j
        pairs=[(i,j) for i in range(n) for j in range(i,n)]
        pos={ij:k for k,ij in enumerate(pairs)}
        symdim=len(pairs)
        # Build constraint rows: for every x, basis y of K_x, evaluation of phi(x,y)
        # phi(x,y)= sum_{i,j} x_i y_j phi_ij ; symmetric coords: diag coeff x_i y_i; offdiag coeff x_i y_j + x_j y_i
        cons=[]
        for x in product(range(p), repeat=n):
            if not any(x): continue
            M=[[0]*n for _ in range(n)]
            for i in range(n):
                xi=x[i]
                if not xi: continue
                base=i*n
                for j in range(n):
                    col=cols[base+j]
                    for k in range(n):
                        if col[k]: M[k][j]=(M[k][j]+xi*col[k])%p
            ker=nullspace_basis(M,p)
            for y in ker:
                row=[0]*symdim
                for a in range(n):
                    for b in range(a,n):
                        if a==b:
                            val=x[a]*y[a]%p
                        else:
                            val=(x[a]*y[b]+x[b]*y[a])%p
                        row[pos[(a,b)]]=val%p
                if any(row): cons.append(row)
        rk=rank_mat(cons,p) if cons else 0
        valid_dim=symdim-rk
        return dict(sym_zjpd=(valid_dim==rank_im), rank_image=rank_im, valid_dim=valid_dim, gap=valid_dim-rank_im)

    def sym_zjpd_witness(self):
        """If not symmetrically zJpd return a symmetric phi array and tensor t in ker mu_J with phi(t)!=0."""
        p=self.p; n=self.n; nn=n*n
        cols=self.product_columns(jordan=True)
        rows_im=[[cols[c][k] for c in range(nn)] for k in range(n)]
        rank_im=rank_mat(rows_im,p)
        pairs=[(i,j) for i in range(n) for j in range(i,n)]
        pos={ij:k for k,ij in enumerate(pairs)}
        symdim=len(pairs)
        cons=[]
        for x in product(range(p), repeat=n):
            if not any(x): continue
            M=[[0]*n for _ in range(n)]
            for i in range(n):
                xi=x[i]
                if not xi: continue
                base=i*n
                for j in range(n):
                    col=cols[base+j]
                    for k in range(n):
                        if col[k]: M[k][j]=(M[k][j]+xi*col[k])%p
            ker=nullspace_basis(M,p)
            for y in ker:
                row=[0]*symdim
                for a in range(n):
                    for b in range(a,n):
                        val=(x[a]*y[a])%p if a==b else (x[a]*y[b]+x[b]*y[a])%p
                        row[pos[(a,b)]]=val%p
                if any(row): cons.append(row)
        Nsp=nullspace_basis(cons,p) if cons else [[1 if i==j else 0 for j in range(symdim)] for i in range(symdim)]
        # symmetric forms as length nn vectors; image of mu_J^* consists of symmetric forms tau(x o y): vector (i,j) = tau(cols[i*n+j])
        # Fsym rows: for each basis tensor coord? map tau (n) -> length nn via cols; as symmetric coordinates phi_ij = tau(cols[ij]).
        # Build vectors in sym coords for each tau basis:
        image_gens=[]
        for k in range(n):
            vec=[0]*symdim
            for (i,j) in pairs:
                if i==j: vec[pos[(i,j)]]=cols[i*n+j][k]
                else: vec[pos[(i,j)]]=cols[i*n+j][k]  # symmetric since cols_ij = cols_ji
            image_gens.append(vec)
        rkF=rank_mat(image_gens,p)
        phi=None
        for v in Nsp:
            if rank_mat(image_gens+[v],p)>rkF:
                phi=v; break
        if phi is None: raise RuntimeError("no symmetric phi")
        # convert to symmetric nn vector and find tensor t in ker(mu_J) with phi(t)!=0
        phinn=[0]*nn
        for a in range(n):
            for b in range(n):
                phinn[a*n+b]=phi[pos[(min(a,b),max(a,b))]]
        K=nullspace_basis(rows_im,p)
        t=None; val=None
        for v in K:
            s=sum(v[c]*phinn[c] for c in range(nn))%p
            if s: t=v; val=s; break
        if t is None: raise RuntimeError("impossible")
        return dict(phi_sym_coords=phi, phi=[[phinn[i*n+j] for j in range(n)] for i in range(n)],
                    t=t, phi_t=val, valid_dim=symdim-len(rref(cons,p)[1]) if cons else symdim, rank_image=rank_im)
