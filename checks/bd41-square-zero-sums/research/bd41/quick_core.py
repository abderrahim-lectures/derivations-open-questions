import time, numpy as np
from finite_algebra import *

def analyze(A, do_bfs=True, verbose=True):
    t0 = time.time()
    S = A.square_zero_elements()
    Cspan = A.commutator_span()
    Sspan = A.span_of_square_zero()
    incl = A.subspace_in_span(Cspan, Sspan)
    if verbose:
        print(f"{A.label}: d={A.d} N={A.n} nS={len(S)} dim[A,A]={Cspan.shape[0]} dimspanS={Sspan.shape[0]} incl={incl}", flush=True)
    if not incl:
        return dict(label=A.label, d=A.d, n=A.n, nS=len(S), dimC=Cspan.shape[0], dimS=Sspan.shape[0], incl=incl)
    t1 = time.time()
    Cmask = A.commutator_elements()
    nc = int(Cmask.sum())
    if verbose:
        print(f"  |commutators|={nc} time={time.time()-t1:.2f}s", flush=True)
    if do_bfs:
        t2 = time.time()
        dist, counts = A.bfs_distances(S)
        cd = dist[Cmask]
        maxk = int(cd.max()) if nc else 0
        # witness: first commutator with max
        w = int(np.nonzero(Cmask & (dist == maxk))[0][0]) if maxk > 0 else 0
        if verbose:
            print(f"  layers={counts} maxk={maxk} witness={A.decode(w)} time={time.time()-t2:.2f}s", flush=True)
        return dict(label=A.label, d=A.d, n=A.n, nS=len(S), dimC=Cspan.shape[0], dimS=Sspan.shape[0], incl=incl, nC=nc, layers=counts, maxk=maxk, witness=A.decode(w), witness_idx=w)
    return dict(label=A.label, d=A.d, n=A.n, nS=len(S), dimC=Cspan.shape[0], dimS=Sspan.shape[0], incl=incl, nC=nc)

if __name__ == "__main__":
    for p in (2,3):
        for n in (2,3):
            for tri in (False, True):
                A = matrix_algebra(p,n,triangular=tri)
                analyze(A)
