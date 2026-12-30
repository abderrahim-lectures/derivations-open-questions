#!/usr/bin/env python3
"""Exhaustive F3 spectrum-candidate normalizability scan for the two
height-2 connected 4-point posets T4a and T4b (incidence dimension 8)."""
import json, time, sys
from spectrum_incidence import Incidence, all_abelian_subspaces
from multi_spectrum import scan

CASES = {
    "T4a": [(0, 1), (0, 2), (0, 3), (1, 2)],
    "T4b": [(0, 1), (0, 2), (1, 2), (3, 2)],
}

def main():
    out = {}
    for name, rel in CASES.items():
        t0 = time.time()
        A = Incidence(3, 4, rel)
        spaces = all_abelian_subspaces(A, 4)
        rec = scan(A, spaces, True)
        rec["elapsed_seconds"] = time.time() - t0
        out[name] = rec
        print(name, "dim", A.N, "abelian", rec["abelian"],
              "candidates", rec["candidates"], "blocked", len(rec["blocked"]),
              "shifts", rec["shifts"], "units", rec["units"], flush=True)
    if len(sys.argv) > 1:
        prefix = sys.argv[1]
        for name, rec in out.items():
            with open(f"{prefix}-{name}.json", "w") as f:
                json.dump(rec, f, indent=2)
                f.write("\n")
    else:
        print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
