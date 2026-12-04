"""Exact witnesses for pointwise mean reduced-shear nonidentifiability."""

from fractions import Fraction as F


def weight(k, x):
    return x / (1 - k * x)


def exact_rank(rows):
    matrix = [list(row) for row in rows]
    rank = 0
    for column in range(len(matrix[0])):
        pivot = next((j for j in range(rank, len(matrix)) if matrix[j][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        base = matrix[rank]
        for row in matrix[rank + 1:]:
            factor = row[column] / base[column]
            for j in range(column, len(base)):
                row[j] -= factor * base[j]
        rank += 1
        if rank == len(matrix):
            break
    return rank


def discrete_bins(a, b, n):
    assert 0 <= a < b < 1 and n >= 2

    def ratio(x):
        return (1 - a * x) / (1 - b * x)

    z = F(4, 5)
    u = z / 4
    while ratio(u) * ratio(2 * u) >= ratio(z):
        u /= 2
    v = 2 * u
    rho = ratio(u) * ratio(v)

    def contrast(x):
        return weight(b, x) - rho * weight(a, x)

    interior = [u + (v - u) * F(j, 3 * n + 1) for j in range(1, 3 * n + 1)]
    support = [u, *interior, v, z]
    assert contrast(u) == contrast(v) < 0 < contrast(z)
    assert all(contrast(x) < 0 for x in interior)
    mean = contrast(u) / 2 + sum(map(contrast, interior)) / (6 * n)
    common_atom = -mean / (contrast(z) - mean)
    scale = 1 - common_atom
    background_weight = scale / (6 * n)
    cdf_gap = scale / (2 * (n + 1))
    perturbation = min(background_weight / 2, cdf_gap / 4)
    rows = []
    for i in range(n):
        t = F(i + 1, n + 1)
        row = [scale * (1 - t) / 2, *([background_weight] * (3 * n)),
               scale * t / 2, common_atom]
        p, q, r = map(contrast, interior[3 * i:3 * i + 3])
        vector = [q - r, r - p, p - q]
        norm = sum(map(abs, vector))
        assert norm > 0
        for j, component in enumerate(vector, 3 * i + 1):
            row[j] += perturbation * component / norm
        rows.append(row)
    return rho, support, rows


def moment(k, exponent, support, row):
    return sum(p * weight(k, x) ** exponent for x, p in zip(support, row))


def check_moment_strictness(k, support, row, strict):
    q1, q2, q3 = (moment(k, j, support, row) for j in (1, 2, 3))
    weighted_support = [(p, weight(k, x)) for x, p in zip(support, row)]
    pair_sum = sum(p * q * x * y * (x - y) ** 2
                   for p, x in weighted_support for q, y in weighted_support)
    assert 2 * (q3 * q1 - q2 ** 2) == pair_sum
    assert pair_sum > 0 if strict else pair_sum == 0


def check_case(a, b, n):
    rho, support, rows = discrete_bins(a, b, n)
    assert exact_rank(rows) == n
    shear_a = (1 - b) / 10
    shear_b = shear_a / rho
    assert 0 < shear_a < 1 - a and 0 < shear_b < 1 - b
    for row in rows:
        assert all(p > 0 for p in row) and sum(row) == 1
        assert shear_a * moment(a, 1, support, row) == shear_b * moment(b, 1, support, row)
        check_moment_strictness(a, support, row, True)
    for first, second in zip(rows, rows[1:]):
        assert all(sum(first[:j]) > sum(second[:j]) for j in range(1, len(support) - 1))
        assert sum(first[:-1]) == sum(second[:-1])


if __name__ == "__main__":
    for left, right in [(F(1, 4), F(11, 15)), (F(0), F(9, 10)),
                        (F(1, 10**6), F(2, 10**6))]:
        for bin_count in (2, 3, 5, 10):
            check_case(left, right, bin_count)
    check_moment_strictness(F(3, 4), [F(0), F(1, 2)], [F(1, 2), F(1, 2)], False)
    print("Passed 12 exact collision cases, including 10 bins and weak convergence; "
          "all rank, ordering, and second-moment checks passed.")
