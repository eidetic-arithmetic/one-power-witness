#!/usr/bin/env python3
"""Exact check of the two successive leading comparisons in one-six.tex.

Formal independent levels X,D,E,F with B_h=(X-D)/2, A_d=(2D+E)/3,
B_d=(4D+F)/5. The point is the count of slots reaching each scale.
The examples test formal leading cancellations only, not the orbit.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial


def vec_add(v, w):
    return tuple(x+y for x, y in zip(v, w))


def summands():
    yield "lower", (0, 0, 0, 0)
    for tag, base, row in [
        ("same", 2, (1, 0, 0, 0)),
        ("opposite", 3, (Q(1, 2), Q(-1, 2), 0, 0)),
        ("difference", 2, (0, Q(2, 3), Q(1, 3), 0)),
        ("difference", 3, (0, Q(4, 5), 0, Q(1, 5))),
    ]:
        for shift in (-1, 0, 1):
            for sign in (1, -1):
                coeffs = tuple(30 * x * sign * Q(base)**shift for x in row)
                assert all(x.denominator == 1 for x in coeffs)
                yield tag, tuple(int(x) for x in coeffs)


def check():
    options = list(summands())
    counts = Counter()
    all_cases = 0
    for values in combinations_with_replacement(options, 6):
        coeffs = (0, 0, 0, 0)
        tags = Counter()
        for typ, vec in values:
            tags[typ] += 1
            coeffs = vec_add(coeffs, vec)
        x, d, e, f = coeffs
        # Insert the unique outer threshold coefficient -x which
        # cancels the leading X term. All others stop at the top.
        all_cases += 1
        if d:
            counts["D decides"] += 1
        elif e or f:
            assert tags["lower"] <= 4
            counts["four or fewer lower slots"] += 1
        else:
            counts["constant"] += 1
        if tags["lower"] == 6:
            assert not (d or e or f)
        if tags["lower"] == 5 and d:
            assert tags["opposite"] or tags["difference"]
    assert all_cases == factorial(30)//(factorial(6)*factorial(24))
    # At seven there can be five slots below a new threshold.
    x, d, e, f = vec_add((1, -1, 0, 0), (0, 1, Q(1, 2), 0))
    assert x == 1 and not d and (e or f)
    print("Six-slot profiles", all_cases)
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    check()
