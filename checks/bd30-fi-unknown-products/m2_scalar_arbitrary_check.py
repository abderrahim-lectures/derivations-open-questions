#!/usr/bin/env python3
"""Exhaustive arbitrary-function test of Theorem 1 on the scalar fields F2 and F3."""
import itertools
import json


def identity_holds(p, a, b, f, g):
    return all((a * x * f[y] + g[x] * y * b) % p == 0
               for x in range(p) for y in range(p))


def predicted(p, a, b, f, g):
    if a == 0 and b == 0:
        return True
    if a == 0:
        return all(value == 0 for value in g)
    if b == 0:
        return all(value == 0 for value in f)
    qs = [q for q in range(p)
          if all(f[y] == q * y * b % p for y in range(p))
          and all(g[x] == -a * x * q % p for x in range(p))]
    return len(qs) == 1


def run(p):
    functions = list(itertools.product(range(p), repeat=p))
    counts = {}
    for a, b in itertools.product(range(p), repeat=2):
        actual = set()
        expected = set()
        for f in functions:
            for g in functions:
                pair = (f, g)
                if identity_holds(p, a, b, f, g):
                    actual.add(pair)
                if predicted(p, a, b, f, g):
                    expected.add(pair)
        assert actual == expected, (p, a, b, actual ^ expected)
        counts[str((a, b))] = len(actual)
    return {"p": p, "status": "OK", "arbitrary_function_pairs_per_constant_pair": len(functions) ** 2,
            "solution_counts_by_constants": counts}


if __name__ == "__main__":
    print(json.dumps([run(2), run(3)], indent=2))
