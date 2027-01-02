#!/usr/bin/env python3
"""Independent exact verification of the M_2(F_2) census.

Unlike work/census.py, this program explicitly enumerates every one of the
16^4 linear maps, computes its actual image, and groups maps by that image.
It never uses the onto-map weight formula or the subspace enumeration from
work/census.py. Annihilation is tested by multiplying all elements of the
three actual image sets. Integers and sets only; no randomness or floats.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import hashlib
import json


def multiply(x, y):
    a, b, c, d = [(x >> i) & 1 for i in range(4)]
    e, f, g, h = [(y >> i) & 1 for i in range(4)]
    entries = [a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h]
    return sum((entry % 2) << i for i, entry in enumerate(entries))


# A linear map is the ordered tuple of images of E11,E12,E21,E22.
image_counts = Counter()
for images in product(range(16), repeat=4):
    image = {0}
    for generator in images:
        image |= {x ^ generator for x in tuple(image)}
    mask = sum(1 << x for x in image)
    image_counts[mask] += 1

assert sum(image_counts.values()) == 16**4
assert len(image_counts) == 67
members = {mask: tuple(x for x in range(16) if mask & (1 << x))
           for mask in image_counts}
for mask, xs in members.items():
    assert len(xs) in (1, 2, 4, 8, 16)
    assert 0 in xs
    assert all((x ^ y) in xs for x in xs for y in xs)

rank_distribution = Counter()
for mask, count in image_counts.items():
    dimension = (len(members[mask]) - 1).bit_length()
    rank_distribution[dimension] += count
assert dict(sorted(rank_distribution.items())) == {
    0: 1, 1: 225, 2: 7350, 3: 37800, 4: 20160}

# Cache whether two actual image sets have zero product.
pair_zero = {}
for a, b in product(image_counts, repeat=2):
    pair_zero[a, b] = all(multiply(x, y) == 0
                          for x in members[a] for y in members[b])

total = 0
nonzero = 0
subspace_total = 0
subspace_nonzero = 0
by_dimensions = Counter()
for a, b, c in product(image_counts, repeat=3):
    zero = all(multiply(multiply(x, y), z) == 0
               for x in members[a] for y in members[b] for z in members[c])
    # A separate necessary/sufficient pair test catches implementation slips
    # in especially simple cases and is used as a cross-check, not a shortcut.
    if pair_zero[a, b] or pair_zero[b, c]:
        assert zero
    if not zero:
        continue
    weight = image_counts[a] * image_counts[b] * image_counts[c]
    dims = tuple((len(members[s]) - 1).bit_length() for s in (a, b, c))
    total += weight
    subspace_total += 1
    by_dimensions[dims] += weight
    if a != 1 and b != 1 and c != 1:
        nonzero += weight
        subspace_nonzero += 1

n = 16**4
assert total - nonzero == 3*n*n - 3*n + 1

# Compare both the totals and every image-dimension count with the first run.
first_text = Path(__file__).with_name("census_output.txt").read_text()
first = json.loads(first_text.split("\ncensus.py sha256:")[0])
assert total == first["solution_map_triples"]
assert nonzero == first["solution_map_triples_all_maps_nonzero"]
assert subspace_total == first["annihilating_subspace_triples"]
assert subspace_nonzero == first["annihilating_subspace_triples_all_nonzero"]
expected_dimensions = {tuple(map(int, key.split("|"))): value
                       for key, value in first["by_image_dimensions"].items()}
assert dict(by_dimensions) == expected_dimensions

print("PASS: independent enumeration of all 65536 linear maps and all 67^3 image triples.")
print("map triples:", total)
print("all maps nonzero:", nonzero)
print("at least one zero map:", total - nonzero)
print("annihilating image-subspace triples:", subspace_total)
print("all image subspaces nonzero:", subspace_nonzero)
print("all", len(by_dimensions), "nonempty image-dimension counts agree with census_output.txt")
print("verify_census.py sha256:", hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
