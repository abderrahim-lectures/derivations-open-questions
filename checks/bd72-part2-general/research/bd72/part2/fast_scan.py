#!/usr/bin/env python3
"""Exact degree-3 scanner with cached monomial tensors and integer NumPy elimination.

Run from the repository root. All arithmetic is int64 with reduction modulo a
prime after every operation; no floating point or randomized checks are used.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import sys
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from research.bd72.exact_linear import format_f, in_span, span_basis, span_dimension
from research.bd72.scan_t2_d3 import coeff_vectors
from research.bd72.run_all import ORDER3


def rref_np(matrix: np.ndarray, p: int, ncols: int):
    rows = np.asarray(matrix, dtype=np.int64) % p
    rows = rows[np.any(rows != 0, axis=1)].copy()
    pivots = []
    r = 0
    for c in range(ncols):
        if r >= len(rows):
            break
        nz = np.nonzero(rows[r:, c] % p)[0]
        if not len(nz):
            continue
        i = r + int(nz[0])
        if i != r:
            rows[[r, i]] = rows[[i, r]]
        rows[r] = (rows[r] * pow(int(rows[r, c]), p - 2, p)) % p
        factors = rows[:, c].copy()
        factors[r] = 0
        nzrows = factors != 0
        if np.any(nzrows):
            rows[nzrows] = (rows[nzrows] - factors[nzrows, None] * rows[r]) % p
        pivots.append(c)
        r += 1
    return rows[:r], pivots


def nullspace_np(matrix: np.ndarray, p: int, ncols: int):
    rows, pivots = rref_np(matrix, p, ncols)
    pivset = set(pivots)
    basis = []
    for free in (j for j in range(ncols) if j not in pivset):
        x = np.zeros(ncols, dtype=np.int64)
        x[free] = 1
        for row, pc in zip(rows, pivots):
            x[pc] = (-int(row[free])) % p
        basis.append([int(v) for v in x])
    return basis


def multiply_index_tensor(mult: np.ndarray, left: np.ndarray, right_indices: np.ndarray):
    """Multiply row vectors `left` by basis elements `right_indices`."""
    rhs = mult[:, right_indices, :].transpose(1, 0, 2)
    return np.einsum("ti,til->tl", left, rhs, optimize=True)


class CachedDegree3:
    def __init__(self, al):
        self.al = al
        self.p = p = al.p
        self.d = d = al.dim
        self.tups = np.asarray(list(product(range(d), repeat=3)), dtype=np.int64)
        self.t = len(self.tups)
        self.mult = np.asarray(al.mult, dtype=np.int64)
        self.base = []
        self.repl = []
        for sig in ORDER3:
            i = self.tups[:, sig[0]]
            j = self.tups[:, sig[1]]
            k = self.tups[:, sig[2]]
            first = self.mult[i, j, :]
            self.base.append(multiply_index_tensor(self.mult, first, k) % p)
            r = np.zeros((self.t, 3, d, d), dtype=np.int64)
            for pos in range(3):
                for q in range(d):
                    inds = [self.tups[:, sig[h]] for h in range(3)]
                    original_pos = sig.index(pos)
                    inds[original_pos] = np.full(self.t, q, dtype=np.int64)
                    first = self.mult[inds[0], inds[1], :]
                    r[:, pos, q, :] = multiply_index_tensor(self.mult, first, inds[2]) % p
            self.repl.append(r)
        self.base = np.asarray(self.base)
        self.repl = np.asarray(self.repl)
        self.der = al.derivation_space_vectors()
        self.std_cache = {}

    def rows(self, co):
        p, d = self.p, self.d
        cs = np.asarray([co[sig] % p for sig in ORDER3], dtype=np.int64)
        fval = np.einsum("s,std->td", cs, self.base, optimize=True) % p
        repl = np.einsum("s,stpqd->tpqd", cs, self.repl, optimize=True) % p
        rows = np.zeros((self.t * d, d * d), dtype=np.int64)
        ti = np.arange(self.t, dtype=np.int64)
        for out in range(d):
            ri = ti * d + out
            for r in range(d):
                rows[ri, r * d + out] = fval[:, r]
            for pos in range(3):
                variables = self.tups[:, pos] * d
                for q in range(d):
                    vals = repl[:, pos, q, out]
                    nz = vals != 0
                    if np.any(nz):
                        rows[ri[nz], variables[nz] + q] = (
                            rows[ri[nz], variables[nz] + q] - vals[nz]
                        ) % p
        return rows, fval

    def compute(self, co):
        p, d = self.p, self.d
        rows, fval = self.rows(co)
        v = nullspace_np(rows, p, d * d)
        image_rref, _ = rref_np(fval, p, d)
        image_key = image_rref.tobytes()
        if image_key not in self.std_cache:
            zb = self.al.center_basis()
            zdim = len(zb)
            nv = zdim * d
            grows = []
            for w in image_rref:
                for k in range(d):
                    row = [0] * nv
                    for j in range(d):
                        wj = int(w[j])
                        if not wj:
                            continue
                        for l in range(zdim):
                            zk = zb[l][k]
                            if zk:
                                row[l * d + j] = (row[l * d + j] + wj * zk) % p
                    if any(row):
                        grows.append(row)
            if grows:
                gb = nullspace_np(np.asarray(grows, dtype=np.int64).reshape(-1, nv), p, nv)
            else:
                gb = [[1 if i == j else 0 for i in range(nv)] for j in range(nv)]
            gam = []
            for g in gb:
                m = [0] * (d * d)
                for j in range(d):
                    for l in range(zdim):
                        glj = g[l * d + j]
                        if glj:
                            for k in range(d):
                                m[j * d + k] = (m[j * d + k] + glj * zb[l][k]) % p
                gam.append(m)
            std = span_basis(self.der + gam, p, d * d)
            self.std_cache[image_key] = (std, len(gam), image_rref)
        std, gdim, image_rref = self.std_cache[image_key]
        vr = span_basis(v, p, d * d)
        vin = all(in_span(x, std, p, d * d) for x in v)
        sin = all(in_span(x, vr, p, d * d) for x in std)
        return {
            "V": v, "Vr": vr, "std": std, "gdim": gdim,
            "image_dim": len(image_rref), "vin": vin, "sin": sin,
            "sumdim": span_dimension(v + std, p, d * d),
        }


def scan(al, limit=None, progress=100):
    cached = CachedDegree3(al)
    polys = coeff_vectors(al.p, 3)
    if limit is not None:
        polys = polys[:limit]
    stats = Counter()
    examples = defaultdict(list)
    failures = []
    t0 = time.time()
    for idx, co in enumerate(polys):
        result = cached.compute(co)
        key = (len(result["V"]), len(result["std"]), result["sumdim"],
               result["gdim"], result["image_dim"], result["vin"], result["sin"])
        stats[key] += 1
        if len(examples[key]) < 4:
            examples[key].append(format_f(co, al.p))
        if not result["vin"]:
            failures.append((co, result))
        if progress and (idx + 1) % progress == 0:
            print(f"progress {idx+1}/{len(polys)} elapsed={time.time()-t0:.1f}s", flush=True)
    print(f"=== {al.name}: forms={len(polys)} dim={al.dim} Der={len(cached.der)} "
          f"elapsed={time.time()-t0:.1f}s ===")
    for key, count in sorted(stats.items()):
        print(f"count={count} key(dimV,dimStd,dimSum,dimGamma,dimImage,VinStd,StdinV)={key}")
        for ex in examples[key]:
            print("  e.g.", ex)
    print("failures", len(failures))
    for co, result in failures:
        print("FAIL", format_f(co, al.p), "coefficients", [co[s] for s in ORDER3],
              "dimV", len(result["V"]), "nonstd_basis_vectors",
              sum(not in_span(v, result["std"], al.p, al.dim ** 2) for v in result["V"]))
    return cached, failures


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("algebra", choices=["T2", "T3", "T4", "B2", "B3", "V3", "diamond4", "chain4"])
    ap.add_argument("p", type=int)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--progress", type=int, default=100)
    args = ap.parse_args()
    from research.bd72.algebras import upper_triangular, block_upper, v3, diamond4, chain
    makers = {
        "T2": lambda: upper_triangular(2, args.p),
        "T3": lambda: upper_triangular(3, args.p),
        "T4": lambda: upper_triangular(4, args.p),
        "B2": lambda: block_upper(2, args.p),
        "B3": lambda: block_upper(3, args.p),
        "V3": lambda: v3(args.p),
        "diamond4": lambda: diamond4(args.p),
        "chain4": lambda: chain(4, args.p),
    }
    scan(makers[args.algebra](), args.limit, args.progress)


if __name__ == "__main__":
    main()
