#!/usr/bin/env python3
"""Independent exact certificate for the two-dimensional BD-47 counterexample."""
import itertools
import json


def add(x, y, p=None):
    z = [x[0] + y[0], x[1] + y[1]]
    return [v % p for v in z] if p else z


def mul(x, y, p=None):
    z = [x[0] * y[0], x[1] * y[1]]
    return [v % p for v in z] if p else z


def omega(x, y, p=None):
    z = x[0] * y[1] + x[1] * y[0]
    return z % p if p else z


def phi(xs, p=None):
    z = (omega(mul(xs[0], xs[1], p), mul(xs[2], xs[3], p), p)
         + omega(mul(xs[0], xs[2], p), mul(xs[1], xs[3], p), p)
         + omega(mul(xs[1], xs[2], p), mul(xs[0], xs[3], p), p))
    return z % p if p else z


def diagonal(x, p=None):
    return (3 * omega(mul(x, x, p), mul(x, x, p), p)) % p if p else 3 * omega(mul(x, x), mul(x, x))


def phi_I(xs, I, p=None):
    one = [1, 1]
    ys = [one if i in I else xs[i] for i in range(3)]
    product = list(xs[3])
    for i in range(3):
        if i in I:
            product = mul(product, xs[i], p)
    return phi(ys + [product], p)


def alt_97(xs, p=None):
    ans = 0
    for mask in range(8):
        I = {i for i in range(3) if mask & (1 << i)}
        term = phi_I(xs, I, p)
        ans += (-1) ** len(I) * term
        if p:
            ans %= p
    return ans % p if p else ans


def main():
    u, v, one = [1, 0], [0, 1], [1, 1]
    # Integral basis checks suffice for (9.7): both sides are multilinear.
    checks_97 = []
    for inds in itertools.product((0, 1), repeat=4):
        xs = [[u, v][i] for i in inds]
        value = alt_97(xs)
        checks_97.append({"basis_tuple": inds, "alternating_sum": value})
    # Symmetry on all basis tuples and all 24 permutations, over the integers.
    symmetry_bad = []
    for inds in itertools.product((0, 1), repeat=4):
        xs = [[u, v][i] for i in inds]
        original = phi(xs)
        for perm in itertools.permutations(range(4)):
            if phi([xs[i] for i in perm]) != original:
                symmetry_bad.append((inds, perm))
    # Exhaustive (9.6) over F_5, exploiting Ann(y) rather than sampling.
    p = 5
    vectors = [list(x) for x in itertools.product(range(p), repeat=2)]
    checked_96 = 0
    bad_96 = []
    for y in vectors:
        ann = [x for x in vectors if mul(x, y, p) == [0, 0]]
        for x1, x2, x3 in itertools.product(ann, repeat=3):
            checked_96 += 1
            if phi([x1, x2, x3, y], p) != 0:
                bad_96.append((x1, x2, x3, y))
    # (9.5) fails already on basis vectors for k=2.
    witness_95 = phi([u, u, v, v])
    # Diagonal evaluations proving that no tau exists when 6 != 0.
    evals = {
        "P(u)": diagonal(u),
        "P(v)": diagonal(v),
        "P(u+v)": diagonal(one),
        "u^4": mul(mul(u, u), mul(u, u)),
        "v^4": mul(mul(v, v), mul(v, v)),
        "(u+v)^4": mul(mul(one, one), mul(one, one)),
    }
    out = {
        "algebra": "K^2 with coordinatewise multiplication; K arbitrary for (9.6),(9.7), and K=C or F_5 for nonrepresentation",
        "omega": "omega((a,b),(c,d))=a*d+b*c",
        "phi_nonzero_structure": "phi(u,u,v,v)=1 and symmetry; all other unordered idempotent-basis values are zero",
        "phi_uuvv": witness_95,
        "97_convention": "slots I are replaced by 1 and the arguments from those slots are multiplied into the last slot",
        "symmetry_bad_cases": symmetry_bad,
        "97_basis_checks": checks_97,
        "96_F5_configurations_checked": checked_96,
        "96_F5_violations": len(bad_96),
        "diagonal_evaluations_over_integers": evals,
        "no_tau": "P(u)=P(v)=0 force tau(u)=tau(v)=0 since u^4=u,v^4=v; then tau((u+v)^4)=0, but P(u+v)=6",
        "95_fails": "For the k=2 block (u,u | v,v), all four cross products are zero but phi=1",
    }
    with open("counterexample_certificate.json", "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("97_basis_checks",)}, indent=2))
    print("97 nonzero basis checks:", [x for x in checks_97 if x["alternating_sum"] != 0])
    assert not symmetry_bad
    assert not bad_96
    assert checked_96 == 16641
    assert all(x["alternating_sum"] == 0 for x in checks_97)
    assert witness_95 == 1
    assert evals["P(u)"] == evals["P(v)"] == 0
    assert evals["P(u+v)"] == 6


if __name__ == "__main__":
    main()
