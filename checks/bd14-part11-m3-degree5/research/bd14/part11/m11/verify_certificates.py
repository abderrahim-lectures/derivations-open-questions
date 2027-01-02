#!/usr/bin/env python3
"""Independent exact verifier for the BD-14 m11 size-33/35--39 certificates."""
from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import sympy as sp

import bd14 as b

HERE = Path(__file__).resolve().parent
SIZES = (35, 36, 37)
BRIDGES = json.loads((HERE / "inputs" / "bridges.json").read_text())


def load_json_gz(name):
    p = HERE / name
    if p.exists():
        return json.loads(p.read_text())
    return json.loads(gzip.open(HERE / (name + ".gz"), "rt").read())


def load_endpoints():
    names = {"edge_01324": (0, 2), "edge_02134": (0, 6),
             "edge_0_1": (0, 1), "edge_0_24": (0, 24),
             "edge_0_8": (0, 8), "edge_0_14": (0, 14)}
    out = {}
    for name, C in names.items():
        ext, U, J, core, rounds = b.comp_data(C)
        eps = []
        for rec in BRIDGES["c2_endpoints"][name]:
            b.orient_cross_record(rec, rec["cw"], rec["tw"], C, b.verts(core))
            eps.append(rec["tw"])
        out[C] = sorted(set(eps))
    assert {C: len(v) for C, v in out.items()} == {
        (0, 2): 12, (0, 6): 12, (0, 1): 8,
        (0, 24): 8, (0, 8): 7, (0, 14): 10}
    return out


def check_generic_flex_algebra():
    """Symbolic proof of f=0 and g=(lambda_T-lambda_C)D E."""
    nc, nt = 2, 3
    n = nc + nt
    a = sp.symbols(f"a0:{n}")
    h0 = sp.symbols(f"h0_0:{n}")
    h1 = sp.symbols(f"h1_0:{n}")
    lC, lT = sp.symbols("lambda_C lambda_T")
    H0C = sum(a[i] * h0[i] for i in range(nc))
    H1C = sum(a[i] * h1[i] for i in range(nc))
    H0T = sum(a[i] * h0[i] for i in range(nc, n))
    H1T = sum(a[i] * h1[i] for i in range(nc, n))
    H0, H1 = H0C + H0T, H1C + H1T
    D = sum(a[c] * a[t] * (h1[c] * h0[t] - h0[c] * h1[t])
            for c in range(nc) for t in range(nc, n))
    xi, eta = H1, -H0
    f_eval = sp.expand(xi * H0 + eta * H1)
    g_eval = sp.expand(lC * (xi * H0C + eta * H1C)
                       + lT * (xi * H0T + eta * H1T))
    assert f_eval == 0
    assert sp.expand(g_eval - (lT - lC) * D) == 0


def check_c1():
    assert len(b.Q0) == 73 and b.CORE0.bit_count() == 58
    assert b.CORE0_ROUNDS == [13, 2]
    records = BRIDGES["line_core0"]
    assert len(records) == 27 and len({r["cw"] for r in records}) == 27
    base = ["01234"] + [b.WORDS[i] for i in b.verts(b.CORE0)]
    for rec in records:
        assert b.verify_line_unit(rec, base) == {b.WORDS[rec["cw"]]: rec["d"]}
    bridge_words = {r["cw"] for r in records}
    closed, rounds = b.closure(b.CORE0 & ~b.mask_of(bridge_words), range(5))
    assert closed == 0 and rounds == [15, 9, 5, 2]
    cores = []
    for gi in range(b.N):
        Qv = b.mask_of([j for j in range(b.N)
                        if j != gi and not ((b.ADJ[gi] >> j) & 1)])
        cv, rd = b.closure(Qv, range(5))
        assert cv.bit_count() == 58 and rd == [13, 2]
        assert cv == b.transform_mask(b.CORE0, gi)
        cores.append(cv)
        support = [b.WORDS[gi]] + [b.WORDS[w] for w in b.verts(cv)]
        for rec in records:
            tr = b.transport_line_record(rec, gi)
            cw = b.ACT[gi][rec["cw"]]
            assert b.verify_line_unit(tr, support, b.WORDS[gi]) == {
                b.WORDS[cw]: rec["d"]}
    assert len(set(cores)) == 120
    for s in (33,) + SIZES:
        assert s - 32 >= 1
        assert b.sat_component_bound(s) is False, (s, "c=1 component bound SAT")
    # Exact controls showing why size 34 and size 32 are not claimed here.
    assert b.sat_component_bound(34) is True
    assert b.sat_component_bound(32) is True
    print("c=1 verified: sizes 33,35,36,37; 27 records on all 120 cores", flush=True)


def check_size(s, endpoints):
    edges = load_json_gz(f"edge{s}.json")
    cases_list = load_json_gz(f"residuals{s}.json")
    cross = load_json_gz(f"cross{s}.json")
    lines = load_json_gz(f"line{s}.json")
    cases = {tuple(c["C"]): (i, c) for i, c in enumerate(cases_list)}
    assert len(edges) == 31 and sum(o["mult"] for o in edges) == 2760
    assert len(cases) == len(cases_list)
    Tsz = s - 2
    B = 120 - s
    disconnected_base = 0
    disconnected_weighted = 0

    for o in edges:
        C = tuple(o["C"])
        ext, U, J, core, rounds = b.comp_data(C)
        images = {tuple(sorted((b.ACT[gi][C[0]], b.ACT[gi][C[1]])))
                  for gi in range(b.N)}
        assert min(images) == C and len(images) == o["mult"]
        assert ext == o["ext"] and U.bit_count() == o["U"]
        assert core.bit_count() == o["core"] and J == o["J"] and rounds == o["rounds"]
        eligible = ext <= B
        assert eligible == o["eligible"]
        expected_rooted = o["mult"] * math.comb(U.bit_count(), Tsz) if eligible else 0
        assert expected_rooted == o["rooted_supports"]
        if not eligible:
            continue
        sat, models = b.disconnected_no_isolated_models(b.verts(U), Tsz)
        assert sat == o["connectivity_SAT"]
        stored_models = {tuple(T) for T in o["disconnected_no_isolated_models"]}
        assert len(stored_models) == len(models) == o["disconnected_no_isolated_count"]
        assert stored_models == set(models), (s, C, "disconnected model mismatch")
        for T in models:
            cert = b.singleton_linkage_certificate(C, b.mask_of(T))
            assert cert["connected"], (s, C, T, cert)
        disconnected_base += len(models)
        disconnected_weighted += o["mult"] * len(models)

        d = core.bit_count() - Tsz
        eps = endpoints.get(C, [])
        if C not in cases:
            assert d < 0 or (eps and d < len(eps)), (s, C, "uncovered closure case")
            continue
        ci, case = cases[C]
        assert case["ext"] == ext and case["mult"] == o["mult"]
        assert case["U"] == b.verts(U) and case["J"] == J
        assert case["core"] == b.verts(core) and case["endpoints"] == eps
        partner_models = b.partner_closed_models(core, J, Tsz, forbidden=eps)
        connected_models = [T for T in partner_models if b.connected(b.mask_of(T))]
        expected_R = {tuple(sorted(set(b.verts(core)) - set(T))) for T in connected_models}
        stored_R = {tuple(R) for R in case["residuals"]}
        assert len(stored_R) == len(case["residuals"])
        assert stored_R == expected_R, (s, C, "partner-closed census mismatch")
        assert o["partner_closed_models"] == len(partner_models)
        assert o["connected_models"] == len(connected_models)
        assert o["disconnected_models"] == len(partner_models) - len(connected_models)

    by_case_cross = {i: [] for i in range(len(cases_list))}
    by_case_line = {i: [] for i in range(len(cases_list))}
    for item in cross:
        by_case_cross[item["case"]].append(item)
    for item in lines:
        by_case_line[item["case"]].append(item)
    cross_base = cross_weighted = line_base = line_weighted = 0
    residual_weighted = 0
    for C, (ci, case) in cases.items():
        core = b.mask_of(case["core"])
        residuals = {tuple(R) for R in case["residuals"]}
        assert len(residuals) == len(case["residuals"])
        coverage = {}
        for item in by_case_cross[ci]:
            ri = item["residual"]
            R = tuple(item["R"])
            assert R == tuple(case["residuals"][ri]) and R in residuals
            T = core & ~b.mask_of(R)
            assert T.bit_count() == Tsz and b.connected(T)
            assert b.no_singleton(T, case["J"])
            if item["record"] is not None:
                assert R not in coverage
                b.verify_cross(item["record"], C, b.verts(T))
                coverage[R] = "cross"
                cross_base += 1
                cross_weighted += case["mult"]
        for item in by_case_line[ci]:
            ri = item["residual"]
            R = tuple(item["R"])
            assert R == tuple(case["residuals"][ri]) and R in residuals
            T = core & ~b.mask_of(R)
            assert item["record"] is not None, (s, C, R, "uncovered residual")
            assert R not in coverage, (s, C, R, "duplicate bridge")
            b.verify_c2_line(item["record"], C, b.verts(T))
            coverage[R] = "line"
            line_base += 1
            line_weighted += case["mult"]
        assert set(coverage) == residuals, (s, C, "missing bridge records",
                                            residuals - set(coverage))
        assert len(by_case_cross[ci]) == len(residuals)
        residual_weighted += case["mult"] * len(residuals)
    assert sum(len(v) for v in by_case_cross.values()) == len(cross)
    assert sum(len(v) for v in by_case_line.values()) == len(lines)
    summary = dict(size=s,
                   c1_rooted=120 * math.comb(73, s - 1),
                   c2_rooted=sum(o["rooted_supports"] for o in edges),
                   residual_base=sum(len(c["residuals"]) for c in cases_list),
                   residual_weighted=residual_weighted,
                   simple_cross_base=cross_base,
                   simple_cross_weighted=cross_weighted,
                   generalized_line_base=line_base,
                   generalized_line_weighted=line_weighted,
                   disconnected_base=disconnected_base,
                   disconnected_weighted=disconnected_weighted)
    assert cross_base + line_base == summary["residual_base"]
    assert cross_weighted + line_weighted == residual_weighted
    print("size", s, json.dumps(summary, sort_keys=True), flush=True)
    return summary


def main():
    check_generic_flex_algebra()
    check_c1()
    endpoints = load_endpoints()
    summaries = [check_size(s, endpoints) for s in SIZES]
    print(json.dumps(summaries, sort_keys=True), flush=True)
    print("=== ALL BD-14 m11 EXACT CHECKS PASSED: c=1 size 33 and c=1/c=2 sizes 35--37 ===", flush=True)


if __name__ == "__main__":
    main()
