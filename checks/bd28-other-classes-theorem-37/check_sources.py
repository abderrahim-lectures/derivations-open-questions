#!/usr/bin/env python3
"""Verify that the local source texts cited in the BD-28 report contain the
quoted statements.  Exact substring checks only; no network access."""

import hashlib
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

CHECKS = [
    ("sources/Bresar2016FiniteDimZPD.txt", [
        "Theorem 3.7.",
        "Remark 3.8.",
        "finding other classes of algebras for which the",
        "Proposition 2.8.",
        "Proposition 2.10.",
        "Proposition 2.16.",
        "Proposition 2.18.",
    ]),
    ("books/zero-product-determined-algebras-2021.txt", [
        "Theorem 2.15",
        "Theorem 2.27",
        "Corollary 1.8",
        "Example 2.6",
        "Example 2.24",
        "Corollary 4.5",
    ]),
    ("sources/AlaminosBresarExtremeraVillena2021ZJPD.txt", [
        "zero Jordan product determined",
    ]),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ok = True
    for rel, needles in CHECKS:
        path = os.path.join(ROOT, rel)
        if not os.path.exists(path):
            print(f"MISSING FILE {rel}")
            ok = False
            continue
        with open(path, "r", encoding="utf-8", errors="ignore") as f:
            text = f.read()
        print(f"{rel} sha256={sha256(path)}")
        for needle in needles:
            present = needle in text
            print(f"  {'OK' if present else 'MISSING'}: {needle!r}")
            if not present:
                ok = False
    if not ok:
        raise SystemExit(1)
    print("ALL SOURCE CITATION CHECKS PASSED")


if __name__ == "__main__":
    main()
