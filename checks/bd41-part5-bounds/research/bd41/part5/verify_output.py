#!/usr/bin/env python3
"""Assertions on the exact BD-41 part-5 reproduction output and JSON files."""
import json
import sys
from pathlib import Path


def main() -> None:
    out_path = Path(sys.argv[1])
    tn_json_path = Path(sys.argv[2])
    meta_path = Path(sys.argv[3])
    poset_results_path = Path(sys.argv[4])
    text = out_path.read_text(encoding="utf-8")

    required = [
        "ALL FINITE CERTIFICATES PASSED",
        "SYMBOLIC REGULAR NORMAL FORM n=4 PASSED",
        "ALL QUIVER THEOREM CHECKS PASSED",
        "|S| = 2112",
        "number of elements of J not in S+S: 512",
        "p=2 r=14 N=16384 |S|=2112",
        "p=3 r=14 N=4782969 |S|=123201",
        "p=2: [U,V] = -a+b+c-d+z-bc-zd",
        "p=3: [U,V] = -a+b+c-d+z-bc-zd",
        "p=5: [U,V] = -a+b+c-d+z-bc-zd",
        "p=7: [U,V] = -a+b+c-d+z-bc-zd",
        "p=5 n=5 |S|=65625 |S+S|=9765625 missing=0",
        "ALL BD41 PART5 LITERATURE CHECKS PASSED",
    ]
    for needle in required:
        assert needle in text, f"missing expected output: {needle}"

    # Both exact quiver membership lines must report zero representations.
    assert text.count("x in S+S? 0") >= 2, "quiver exact membership line missing"

    tn = json.loads(tn_json_path.read_text(encoding="utf-8"))
    assert tn["all_checks_passed"] is True
    assert sum(r["matrices_exhaustively_checked"] for r in tn["records"]) == 93676
    assert sum(r["regular_matrices_two_summands_checked"] for r in tn["records"]) == 12995
    assert all(r["four_summand_identities_passed"] for r in tn["records"])

    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    assert meta["unlabelled_rooted_trees"] == 115
    assert meta["selected_height_at_least_5"] == 57
    assert meta["max_radical_dim"] == 24

    lines = [line for line in poset_results_path.read_text(encoding="utf-8").splitlines()
             if line and not line.startswith(("SUMMARY", "DONE"))]
    assert len(lines) == 57, len(lines)
    assert all("missing=0" in line for line in lines)
    print("BD41 PART5 OUTPUT ASSERTIONS PASSED")


if __name__ == "__main__":
    main()
