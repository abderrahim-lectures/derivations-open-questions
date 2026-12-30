import sys, time, json, numpy as np
from finite_algebra import *
from bd41_core import *

def analyze_J(p, n, compute_comm=False):
    t0=time.time()
    A = matrix_algebra(p, n, triangular=True, label=f"T{n}(F{p})")
    idx = radical_basis_indices(A)
    B = np.eye(A.d, dtype=np.int64)[idx]
    V = Space(A, B)
    print(f"{A.label}: d={A.d} Jdim={V.r} Jsize={V.n}", flush=True)
    Smask = V.square_zero_elements_ambient_check()
    nS=int(Smask.sum())
    print(f"  |S|={nS} time={time.time()-t0:.2f}s", flush=True)
    if compute_comm:
        Cmask,Cspan = V.commutator_mask_and_span()
        print(f"  |C|={int(Cmask.sum())} dimC={Cspan.shape[0]}", flush=True)
    else:
        Cmask=None
    t1=time.time()
    dist, counts = V.bfs_distances(Smask)
    print(f"  layers={counts} maxdist={int(dist.max())} reached={int((dist>=0).sum())} bfs_time={time.time()-t1:.2f}s", flush=True)
    # elements at max distance
    mx=int(dist.max())
    maxidx=np.nonzero(dist==mx)[0]
    print(f"  maxdist elements count={len(maxidx)}; first few coords:")
    for ii in maxidx[:5]:
        print("   ", V.decode(int(ii)), "ambient", V.ambient(np.array([V.decode(int(ii))]))[0].tolist())
    return A,V,Smask,Cmask,dist

if __name__=="__main__":
    p=int(sys.argv[1]); n=int(sys.argv[2]); cc = len(sys.argv)>3 and sys.argv[3]=='comm'
    analyze_J(p,n,cc)
