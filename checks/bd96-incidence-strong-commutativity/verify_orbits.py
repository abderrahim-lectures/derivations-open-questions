#!/usr/bin/env python3
"""Exact F_2 check of all commuting-graph automorphism orbits of D.

For every connected poset on four points, this enumerates the
automorphism group of the quotient graph of twin classes with the pure-Python
enumerator `aut_enum.py`, and checks that every image of the diagonal
subalgebra D is normalized by a shift and an inner automorphism.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "research", "bd96"))
import all4_f2_full_graph_autos as M
from aut_enum import enum_autos


def quotient_aut_gens(qadj):
    autos = enum_autos(qadj)
    return len(autos), autos


def main():
    M.quotient_aut_gens = quotient_aut_gens
    reps = M.connected_reps(4)
    print("connected unlabeled 4-posets:", len(reps))
    all_bad = 0
    for idx, P in enumerate(reps):
        rels = sorted((i, j) for (i, j) in P if i != j)
        res = M.analyze_poset(P)
        print(f"[{idx}] dim={res['d']} rels={rels} classes={res['classes']} "
              f"quotAut={res['quot_aut']} orbit={res['orbit']} units={res['units']} "
              f"bad={res['bad']}")
        all_bad += len(res["bad"])
    print("TOTAL BAD IMAGES:", all_bad)


if __name__ == "__main__":
    main()
