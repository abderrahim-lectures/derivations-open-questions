#!/usr/bin/env python3
"""Independent exact symbolic check of the regular normal-form recurrence."""
import sympy as sp

n = 4
r = sp.zeros(n)
for i in range(n):
    for j in range(i + 1, n):
        r[i, j] = sp.Symbol(f"r{i}{j}", nonzero=True)
jordan = sp.zeros(n)
for i in range(n - 1):
    jordan[i, i + 1] = 1
x = sp.zeros(n)
x[0, 0] = 1
for j in range(1, n):
    for i in range(j - 1, -1, -1):
        tail = sum(r[i, k] * x[k, j] for k in range(i + 2, j + 1))
        x[i + 1, j] = sp.expand((x[i, j - 1] - tail) / r[i, i + 1])
assert sp.simplify(r * x - x * jordan) == sp.zeros(n)
for j in range(1, n):
    expected = 1 / sp.prod(r[t, t + 1] for t in range(j))
    assert sp.simplify(x[j, j] - expected) == 0
print("SYMBOLIC REGULAR NORMAL FORM n=4 PASSED")
print("upper intertwiner X:")
print(x)
