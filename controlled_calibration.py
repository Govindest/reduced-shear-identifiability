"""Exact grid control of a separated-bin calibration certificate.

The synthetic coordinate is chi_source/chi_lens in a flat distance model.
This is an arithmetic control of the idealized mean-only model.
"""

from fractions import Fraction as Q


def efficiency(distance_ratio):
    return 1 - 1 / distance_ratio


def mean_and_derivative(kappa, support):
    values = [x / (1 - kappa * x) for x in support]
    return sum(values) / len(values), sum(x * x for x in values) / len(values)


def replay():
    lower = [efficiency(Q(10 + i, 10)) for i in range(1, 6)]
    upper = [efficiency(Q(10 + i, 10)) for i in range(11, 16)]
    d = Q(1, 20)
    g = min(upper) - max(lower) - 2 * d
    assert g > 0
    checks = 0
    for low_shift in (-d, Q(0), d):
        for upper_shift in (-d, Q(0), d):
            lo = [x + low_shift for x in lower]
            hi = [x + upper_shift for x in upper]
            for index in range(81):
                kappa = Q(index, 100)
                ml, dl = mean_and_derivative(kappa, lo)
                mh, dh = mean_and_derivative(kappa, hi)
                assert dh / mh - dl / ml >= g
                checks += 1
    print(f"{checks} exact controls passed; certified derivative floor {g}.")


if __name__ == "__main__":
    replay()
