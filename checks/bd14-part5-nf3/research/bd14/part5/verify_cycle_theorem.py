#!/usr/bin/env python3
"""Self-contained exact checker for the degree-6 six-cycle theorem on M_3.

No third-party packages and no randomized or floating-point arithmetic.
The mathematical proof using these certificates is in cycle_theorem.md.
"""
import itertools
import json

C = ['012345', '123450', '234501', '345012', '450123', '501234']
UNITS = [(r, c) for r in range(3) for c in range(3)]


def product(word, assignment):
    r, c = assignment[int(word[0])]
    for pos in range(1, 6):
        a, b = assignment[int(word[pos])]
        if c != a:
            return None
        c = b
    return (r, c)


def standardize(s):
    labels = {x: str(i) for i, x in enumerate(sorted(set(s)))}
    return ''.join(labels[x] for x in s)


def delete(word, variables):
    forbidden = {str(j) for j in variables}
    return standardize(''.join(x for x in word if x not in forbidden))


def determinant(a):
    """Bareiss exact integer determinant."""
    n = len(a)
    m = [list(row) for row in a]
    sign = 1
    previous = 1
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if m[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            m[k], m[pivot] = m[pivot], m[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = m[i][j]*m[k][k] - m[i][k]*m[k][j]
                assert numerator % previous == 0
                m[i][j] = numerator//previous
        previous = m[k][k]
        for i in range(k + 1, n):
            m[i][k] = 0
    return sign*m[-1][-1]


def connected(n, edges):
    adjacency = [set() for _ in range(n)]
    for j, k, _ in edges:
        adjacency[j].add(k)
        adjacency[k].add(j)
    seen = {0}
    stack = [0]
    while stack:
        j = stack.pop()
        for k in adjacency[j]:
            if k not in seen:
                seen.add(k)
                stack.append(k)
    return len(seen) == n


def main():
    # Find and independently verify six full relative isolating tuples.
    isolating = {}
    scanned = 0
    for assignment in itertools.product(UNITS, repeat=6):
        scanned += 1
        values = [product(word, assignment) for word in C]
        nonzero = [i for i, value in enumerate(values) if value is not None]
        if len(nonzero) == 1 and nonzero[0] not in isolating:
            i = nonzero[0]
            isolating[i] = {'assignment': assignment, 'value': values[i]}
            if len(isolating) == 6:
                break
    assert len(isolating) == 6
    for i in range(6):
        assignment = isolating[i]['assignment']
        values = [product(word, assignment) for word in C]
        assert values[i] == isolating[i]['value'] is not None
        assert all(values[j] is None for j in range(6) if j != i)
    print('matrix-unit assignments scanned for six isolating tuples:', scanned)
    for i in range(6):
        print('isolate', C[i], 'assignment', isolating[i]['assignment'],
              'value', isolating[i]['value'])

    # Single and double deletion maps.
    single = {j: [delete(word, (j,)) for word in C] for j in range(6)}
    double = {(j, k): [delete(word, (j, k)) for word in C]
              for j, k in itertools.combinations(range(6), 2)}

    # Rows of the combined single-contraction map C -> direct_sum_j P_5.
    row_data = []
    for j in range(6):
        for key in sorted(set(single[j])):
            row_data.append(((j, key), [int(single[j][i] == key) for i in range(6)]))
    minor = None
    for chosen in itertools.combinations(range(len(row_data)), 6):
        det = determinant([row_data[i][1] for i in chosen])
        if abs(det) == 1:
            minor = (chosen, det)
            break
    assert minor is not None
    chosen, det = minor
    print('combined contraction matrix rows:', len(row_data))
    print('unimodular 6x6 minor determinant:', det)
    print('minor rows:', [row_data[i][0] for i in chosen])
    print('minor matrix:', [row_data[i][1] for i in chosen])

    # Certify every nonempty support in C.
    support_certificates = {}
    counts = {'injective_single_contraction': 0,
              'connected_forced_double_contractions': 0}
    for mask in range(1, 64):
        support = [i for i in range(6) if (mask >> i) & 1]
        injective = [j for j in range(6)
                     if len({single[j][i] for i in support}) == len(support)]
        if injective:
            support_certificates[mask] = {'type': 'injective', 'j': injective[0]}
            counts['injective_single_contraction'] += 1
            continue
        forced = []
        for j, k in itertools.combinations(range(6), 2):
            fibres = {}
            for i in support:
                fibres.setdefault(double[(j, k)][i], []).append(i)
            singletons = [words[0] for words in fibres.values() if len(words) == 1]
            if singletons:
                forced.append((j, k, singletons[0]))
        assert forced and connected(6, forced), (mask, support, forced)
        support_certificates[mask] = {'type': 'connected', 'forced_edges': forced}
        counts['connected_forced_double_contractions'] += 1
    assert len(support_certificates) == 63
    print('support certificate counts:', counts)
    print('uncertified supports: 0')

    serializable = {
        'cycle_words': C,
        'isolating_tuples': {C[i]: isolating[i] for i in range(6)},
        'contraction_minor': {'determinant': det,
                              'rows': [row_data[i][0] for i in chosen],
                              'matrix': [row_data[i][1] for i in chosen]},
        'support_certificates': {str(k): v for k, v in support_certificates.items()}
    }
    with open('cycle_theorem_certificate.json', 'w') as out:
        json.dump(serializable, out, indent=2)
    print('wrote cycle_theorem_certificate.json')
    print('THEOREM VERIFIED: for every field F, f,g in span(C) on M_3(F),')
    print('Z(f) subseteq Z(g) implies g = lambda f; moreover PI_{3,6} cap span(C) = 0.')


if __name__ == '__main__':
    main()
