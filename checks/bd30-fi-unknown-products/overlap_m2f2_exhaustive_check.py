#!/usr/bin/env python3
"""Directly evaluate every pair in the M_2(F_2) certificate on every x.

Run m2f2_certificate.py verify as well: that recomputes the equation ranks,
which proves that this certificate contains all solutions.  This script
checks the certified pairs themselves without using the equation builder.
"""
from overlap_m2f2_certificate import (CERTIFICATE, map_values, mat_mul,
                              parse_certificate)


def main():
    entries = parse_certificate(CERTIFICATE.read_text())
    bases = dict(entries)
    # Bytes are sufficient because every matrix value is in 0..15.
    values = [bytes(map_values(code)) for code in range(1 << 16)]
    total = 0
    both_nonzero = 0
    # Unlisted f have empty basis and contribute their single pair (f,0).
    for f in range(1 << 16):
        basis = bases.get(f, [])
        span = [0]
        for b in basis:
            span += [g ^ b for g in span]
        assert len(span) == 1 << len(basis)
        for g in span:
            for x in range(16):
                fx = values[f][x]
                gx = values[g][x]
                assert mat_mul(mat_mul(fx, x), gx) == 0, (f, g, x)
            total += 1
            if f and g:
                both_nonzero += 1
    assert total == 149323
    assert both_nonzero == 18252
    print(f"directly verified all {total} certified pairs on all 16 matrices x")
    print(f"directly verified {both_nonzero} pairs with both maps nonzero")


if __name__ == "__main__":
    main()
