#!/usr/bin/env python3
"""Exact certificates for the bilinear unseparated FI notes.

No floating point and no randomness are used.  The main census exhausts all
F_2-linear (equivalently, additive) maps M_2(F_2) -> M_2(F_2).  A map is
encoded by the four images of E11,E12,E21,E22, hence by 16 bits.

For each g, the conditions on f are homogeneous linear equations in its 16
coefficients.  We compute their reduced row echelon form over F_2, enumerate
the whole nullspace, and directly check every resulting ordered pair on all
16 pairs of basis matrices.  Bilinearity makes that basis check equivalent
to checking all x,y in M_2(F_2).
"""

import argparse
import hashlib
from collections import Counter
from itertools import product

NMAP = 1 << 16


def matrix_multiply_f2(a, b):
    """Multiply two row-major bit-encoded 2x2 matrices over F_2."""
    a00, a01, a10, a11 = ((a >> i) & 1 for i in range(4))
    b00, b01, b10, b11 = ((b >> i) & 1 for i in range(4))
    return (
        ((a00 & b00) ^ (a01 & b10))
        | (((a00 & b01) ^ (a01 & b11)) << 1)
        | (((a10 & b00) ^ (a11 & b10)) << 2)
        | (((a10 & b01) ^ (a11 & b11)) << 3)
    )


MUL = tuple(
    tuple(matrix_multiply_f2(a, b) for b in range(16)) for a in range(16)
)
IMAGES = tuple(
    tuple((code >> (4 * i)) & 15 for i in range(4)) for code in range(NMAP)
)


def is_scalar_f2(a):
    return (
        ((a >> 1) & 1) == 0
        and ((a >> 2) & 1) == 0
        and (a & 1) == ((a >> 3) & 1)
    )


def det_f2(a):
    return ((a & 1) & ((a >> 3) & 1)) ^ (((a >> 1) & 1) & ((a >> 2) & 1))


def map_code(images):
    return sum(image << (4 * i) for i, image in enumerate(images))


def apply_map(code, x):
    result = 0
    for i, image in enumerate(IMAGES[code]):
        if (x >> i) & 1:
            result ^= image
    return result


def image_subspace_mask(g):
    """Return a 4-bit mask of the vectors in span_y im(g(y)).

    Vector v in F_2^2 is encoded by its two coordinates in bits 0,1.
    The subspace mask has bit v set exactly when v belongs to the subspace.
    It suffices to use the columns of the four basis images of g.
    """
    subspace = 1  # only vector 0
    for a in IMAGES[g]:
        columns = (
            (a & 1) | (((a >> 2) & 1) << 1),
            ((a >> 1) & 1) | (((a >> 3) & 1) << 1),
        )
        for v in columns:
            old_vectors = [u for u in range(4) if (subspace >> u) & 1]
            for u in old_vectors:
                subspace |= 1 << (u ^ v)
    return subspace


def subspace_dimension(subspace):
    size = subspace.bit_count()
    assert size in (1, 2, 4)
    return size.bit_length() - 1


def matrix_vector_f2(a, v):
    """Multiply a bit-encoded matrix by a two-coordinate bit vector."""
    v0, v1 = v & 1, (v >> 1) & 1
    r0 = ((a & 1) & v0) ^ (((a >> 1) & 1) & v1)
    r1 = (((a >> 2) & 1) & v0) ^ (((a >> 3) & 1) & v1)
    return r0 | (r1 << 1)


def geometric_zero_maps(subspace):
    """Enumerate all linear f:R->L_U directly, without equation rows."""
    vectors = [v for v in range(4) if (subspace >> v) & 1]
    killing = [
        a for a in range(16)
        if all(matrix_vector_f2(a, v) == 0 for v in vectors)
    ]
    assert len(killing) in (1, 4, 16)
    return sorted(map_code(images) for images in product(killing, repeat=4))


def inverse_f2(b):
    inverses = [
        a for a in range(16)
        if MUL[a][b] == 9 and MUL[b][a] == 9
    ]
    assert len(inverses) == 1
    return inverses[0]


def equation_rows():
    """Precompute linear equations for f(E_i)*B, for every matrix B.

    Unknown bit 4*i+m is coordinate m of f(E_i).  ZROWS gives four equations
    saying that the product is zero.  CROWS gives three equations saying
    that it is scalar: off-diagonal entries vanish and the diagonal entries
    are equal (their sum is zero in characteristic two).
    """
    zrows = [[None] * 16 for _ in range(4)]
    crows = [[None] * 16 for _ in range(4)]
    for i in range(4):
        for b in range(16):
            z = [0, 0, 0, 0]
            c = [0, 0, 0]
            for m in range(4):
                product = MUL[1 << m][b]
                unknown = 1 << (4 * i + m)
                for coordinate in range(4):
                    if (product >> coordinate) & 1:
                        z[coordinate] |= unknown
                if (product >> 1) & 1:
                    c[0] |= unknown
                if (product >> 2) & 1:
                    c[1] |= unknown
                if ((product & 1) ^ ((product >> 3) & 1)):
                    c[2] |= unknown
            zrows[i][b] = tuple(z)
            crows[i][b] = tuple(c)
    return zrows, crows


ZROWS, CROWS = equation_rows()


def rows_for_g(g):
    zero_rows = []
    central_rows = []
    images = IMAGES[g]
    for i in range(4):
        for j in range(4):
            zero_rows.extend(ZROWS[i][images[j]])
            central_rows.extend(CROWS[i][images[j]])
    return zero_rows, central_rows


def nullspace_basis(rows, n=16):
    """RREF over F_2; return a basis of {x in F_2^n : row*x=0 for all rows}."""
    a = [row for row in rows if row]
    original = list(a)
    rank = 0
    pivots = []
    for column in range(n - 1, -1, -1):
        pivot = next(
            (i for i in range(rank, len(a)) if (a[i] >> column) & 1), None
        )
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        for i in range(len(a)):
            if i != rank and ((a[i] >> column) & 1):
                a[i] ^= a[rank]
        pivots.append(column)
        rank += 1
        if rank == len(a):
            break
    a = a[:rank]
    pivot_set = set(pivots)
    free_columns = [column for column in range(n) if column not in pivot_set]
    basis = []
    for free in free_columns:
        vector = 1 << free
        for i, pivot in enumerate(pivots):
            if (a[i] >> free) & 1:
                vector |= 1 << pivot
        basis.append(vector)
    for vector in basis:
        for row in original:
            assert (row & vector).bit_count() % 2 == 0
    return basis


def enumerate_nullspace(basis):
    values = [0]
    for vector in basis:
        values += [value ^ vector for value in values]
    values.sort()
    assert len(values) == 1 << len(basis)
    assert len(set(values)) == len(values)
    return values


def direct_check(f, g):
    """Return (all products zero, all products scalar) on basis pairs."""
    zero = True
    central = True
    for a in IMAGES[f]:
        for b in IMAGES[g]:
            product = MUL[a][b]
            if product != 0:
                zero = False
            if not is_scalar_f2(product):
                central = False
    return zero, central


def special_central_g_maps():
    """Maps g(y)=gamma(y)B with gamma nonzero and B invertible."""
    result = {}
    for functional in range(1, 16):
        for b in range(16):
            if det_f2(b) != 1:
                continue
            images = tuple(b if (functional >> i) & 1 else 0 for i in range(4))
            g = map_code(images)
            assert g not in result
            result[g] = (functional, b)
    assert len(result) == 90  # 15 nonzero functionals times |GL_2(F_2)|=6
    return result


def update_hash(digest, g, f_values):
    for f in f_values:
        digest.update(g.to_bytes(2, "little"))
        digest.update(f.to_bytes(2, "little"))


def census(limit):
    assert 1 <= limit <= NMAP
    special = special_central_g_maps()
    zero_ranks = Counter()
    central_ranks = Counter()
    subspaces = Counter()
    zero_pairs = 0
    central_pairs = 0
    both_nonzero_zero_pairs = 0
    nonzero_central_pairs = 0
    zero_hash = hashlib.sha256()
    central_hash = hashlib.sha256()

    for g in range(limit):
        zero_rows, central_rows = rows_for_g(g)
        zero_basis = nullspace_basis(zero_rows)
        central_basis = nullspace_basis(central_rows)
        zero_values = enumerate_nullspace(zero_basis)
        central_values = enumerate_nullspace(central_basis)
        nz = len(zero_values)
        nc = len(central_values)
        rz = 16 - len(zero_basis)
        rc = 16 - len(central_basis)
        zero_ranks[rz] += 1
        central_ranks[rc] += 1

        subspace = image_subspace_mask(g)
        dimension = subspace_dimension(subspace)
        subspaces[(subspace, dimension)] += 1
        # Geometric prediction: dim L_U=2(2-dim U), and f is an arbitrary
        # linear map from the 4-dimensional ring into L_U.
        assert nz == 1 << (8 * (2 - dimension))

        if g in special:
            functional, b = special[g]
            assert dimension == 2 and nz == 1 and nc == 16
            # Recover g directly from its defining functional and matrix.
            for x in range(16):
                gamma = (functional & x).bit_count() & 1
                assert apply_map(g, x) == (b if gamma else 0)
        else:
            assert nc == nz

        update_hash(zero_hash, g, zero_values)
        update_hash(central_hash, g, central_values)
        zero_pairs += nz
        central_pairs += nc

        zero_set = set(zero_values)
        central_set = set(central_values)
        assert zero_values == geometric_zero_maps(subspace)
        assert zero_set <= central_set
        if g in special:
            b = special[g][1]
            inverse = inverse_f2(b)
            expected_central = {
                map_code(tuple(inverse if (alpha >> i) & 1 else 0 for i in range(4)))
                for alpha in range(16)
            }
            assert len(expected_central) == 16
            assert central_set == expected_central
        else:
            assert central_set == zero_set
        for f in central_values:
            is_zero, is_central = direct_check(f, g)
            assert is_central
            assert is_zero == (f in zero_set)
            if is_zero and f != 0 and g != 0:
                both_nonzero_zero_pairs += 1
            if not is_zero:
                nonzero_central_pairs += 1
        # Directly check the zero list too, including its membership test.
        for f in zero_values:
            is_zero, is_central = direct_check(f, g)
            assert is_zero and is_central

    result = {
        "limit": limit,
        "zero_ranks": zero_ranks,
        "central_ranks": central_ranks,
        "subspaces": subspaces,
        "zero_pairs": zero_pairs,
        "central_pairs": central_pairs,
        "both_nonzero_zero_pairs": both_nonzero_zero_pairs,
        "nonzero_central_pairs": nonzero_central_pairs,
        "zero_hash": zero_hash.hexdigest(),
        "central_hash": central_hash.hexdigest(),
    }

    if limit == NMAP:
        assert zero_pairs == 326146
        assert central_pairs == 327496
        assert both_nonzero_zero_pairs == 195075
        assert nonzero_central_pairs == 1350
        assert central_pairs - zero_pairs == 1350
        assert dict(zero_ranks) == {0: 1, 8: 765, 16: 64770}
        assert dict(central_ranks) == {0: 1, 8: 765, 12: 90, 16: 64680}
        expected_subspaces = {
            (1, 0): 1,
            (3, 1): 255,
            (5, 1): 255,
            (9, 1): 255,
            (15, 2): 64770,
        }
        assert dict(subspaces) == expected_subspaces
    return result


# Generic exact matrix arithmetic for the displayed examples.
def digits_matrix(code, p):
    result = []
    for _ in range(4):
        result.append(code % p)
        code //= p
    return tuple(result)


def generic_matrices(p):
    return [digits_matrix(code, p) for code in range(p**4)]


def generic_add(a, b, p):
    return tuple((x + y) % p for x, y in zip(a, b))


def generic_multiply(a, b, p):
    return (
        (a[0] * b[0] + a[1] * b[2]) % p,
        (a[0] * b[1] + a[1] * b[3]) % p,
        (a[2] * b[0] + a[3] * b[2]) % p,
        (a[2] * b[1] + a[3] * b[3]) % p,
    )


def verify_examples():
    output = []
    for p in (2, 3):
        matrices = generic_matrices(p)
        zero = (0, 0, 0, 0)
        e11 = (1, 0, 0, 0)
        e22 = (0, 0, 0, 1)
        identity = (1, 0, 0, 1)

        def f1(x):
            return generic_multiply(x, e22, p)

        def g1(y):
            return generic_multiply(e11, y, p)

        def f2(x):
            return generic_multiply(x, e11, p)

        def g2(y):
            return generic_multiply(e22, y, p)

        maps = (f1, g1, f2, g2)
        for function in maps:
            assert any(function(x) != zero for x in matrices)
            for x in matrices:
                for z in matrices:
                    assert function(generic_add(x, z, p)) == generic_add(
                        function(x), function(z), p
                    )
        term_pair_count = 0
        for x in matrices:
            for y in matrices:
                term1 = generic_multiply(f1(x), g1(y), p)
                term2 = generic_multiply(f2(x), g2(y), p)
                assert term1 == zero and term2 == zero
                term_pair_count += 1
        output.append(
            f"M_2(F_{p}): four nonzero additive maps, both individual terms zero; "
            f"checked {term_pair_count} ordered (x,y) pairs and all additivity squares"
        )

        cancellation_pairs = 0
        for x in matrices:
            for y in matrices:
                xy = generic_multiply(x, y, p)
                value = generic_add(xy, xy, p)
                if p == 2:
                    assert value == zero
                    cancellation_pairs += 1
                elif x == identity and y == identity:
                    assert value == (2, 0, 0, 2)
        if p == 2:
            output.append(
                f"M_2(F_2): xy+xy=0 for f1=f2=g1=g2=id; checked {cancellation_pairs} pairs"
            )
        else:
            output.append("M_2(F_3): same cancellation law fails at x=y=I; 2I=(2,0,0,2)")

    # Codes of the explicit nonzero one-term zero-product pair in the census.
    f_code = map_code((0, 2, 0, 8))       # f(x)=x E22
    g_code = map_code((1, 2, 0, 0))       # g(y)=E11 y
    assert (f_code, g_code) == (32800, 33)
    assert direct_check(f_code, g_code) == (True, True)
    assert any(apply_map(f_code, x) != 0 for x in range(16))
    assert any(apply_map(g_code, y) != 0 for y in range(16))
    for x in range(16):
        for y in range(16):
            assert MUL[apply_map(f_code, x)][apply_map(g_code, y)] == 0
    output.append(
        "M_2(F_2): f(x)=xE22, g(y)=E11y are nonzero and f(x)g(y)=0; "
        f"map codes (f,g)=({f_code},{g_code}); checked all 256 ordered pairs"
    )
    return output


def print_rank_distribution(name, counts):
    print(name)
    for rank in sorted(counts):
        g_count = counts[rank]
        f_per_g = 1 << (16 - rank)
        print(
            f"  rank={rank:2d}: g_count={g_count:5d}, "
            f"f_per_g={f_per_g:5d}, contribution={g_count * f_per_g}"
        )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--limit",
        type=int,
        default=NMAP,
        help="smoke-test only the first LIMIT g maps (default: all 65536)",
    )
    args = parser.parse_args()
    print("Exact arithmetic only: integers modulo 2 or 3; no randomness, no floating point")
    print("Main census: R=M_2(F_2), n=1, all additive (=F_2-linear) ordered map pairs")
    result = census(args.limit)
    print(f"g_maps_exhausted={result['limit']}")
    print("Subspace census (mask bits are vectors 0,1,2,3 in F_2^2):")
    for (mask, dimension), count in sorted(result["subspaces"].items()):
        print(f"  U_mask={mask:2d}, dim_U={dimension}: g_count={count}")
    print_rank_distribution("Zero-identity equation ranks:", result["zero_ranks"])
    print_rank_distribution("Central-identity equation ranks:", result["central_ranks"])
    print(f"zero_pairs={result['zero_pairs']}")
    print(f"central_pairs={result['central_pairs']}")
    print(f"both_nonzero_zero_pairs={result['both_nonzero_zero_pairs']}")
    print(f"nonzero_central_pairs={result['nonzero_central_pairs']}")
    print(f"zero_pair_sha256={result['zero_hash']}")
    print(f"central_pair_sha256={result['central_hash']}")
    for line in verify_examples():
        print(line)
    if args.limit == NMAP:
        print("ALL FULL-CENSUS AND EXAMPLE ASSERTIONS PASSED")
    else:
        print("SMOKE TEST PASSED (partial g range; full expected counts not asserted)")


if __name__ == "__main__":
    main()
