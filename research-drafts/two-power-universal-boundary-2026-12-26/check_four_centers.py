#!/usr/bin/env python3
"""Exact checks for four-centers.tex on two independent integer grids.

Verify the purge for a rational target on a finite range of signed depths.
The two correction offsets are unbounded. Finite coverage is certified by
comparison with all truncations and an explicit geometric error.
"""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import isqrt


def check_groups(g):
    """Exhaust the three-term single-base groups, with ties."""
    reduced = total = 0
    minimum = 1
    for k, l in combinations_with_replacement(range(11), 2):
        for x, y, z in product((-2, -1, 1, 2), repeat=3):
            vals = (x, F(y, g**k), F(z, g**l))
            total += 1
            if any(not sum(v for i, v in enumerate(vals) if (mask >> i) & 1)
                   for mask in range(1, 8)):
                continue
            reduced += 1
            minimum = min(minimum, abs(sum(vals)))
    assert 0 < reduced < total
    return total, reduced, minimum


D = 30
M = 2**(2*D)
P = isqrt(7*M*M//10)
assert 7*M*M >= 10*P*P and 7*M*M < 10*(P+1)**2
assert 4*M < 5*P and 10*P < 9*M
CUT = 128
# 1/g^k with k > CUT is replaced by zero.
# For 1 <= u,v <= 3, errors in u and v of at most 2 * 2^-CUT
# move u/v by at most 8 * 2^-CUT. The leading factor is at most 4.
assert 32 * M*M < 2**CUT


def corrections(g):
    one = g**CUT
    terms = [0] + [g**i for i in range(CUT+1)]
    group1 = [one+t for t in terms]
    group2 = sorted(one+t+u for t, u in combinations_with_replacement(terms, 2))
    return one, group1, group2


def verify(target, depths, denominator):
    p, q = target.numerator, target.denominator
    assert 2*q < 3*p and p < q
    one_a, a1, a2 = corrections(2)
    one_b, b1, b2 = corrections(3)
    # The three families have 2+0, 1+1 and 0+2 corrections.
    configurations = len(a2) + len(a1)*len(b1) + len(b2)
    lead_count = 0
    tested = 0
    for d in depths:
        assert abs(d) <= 128
        tolerance_den = denominator(d)
        assert 12 < tolerance_den <= M*M
        # For |e|>128, the leading factor is outside [1/6,4].
        assert 6 * 2**128 < 3**129
        for e in range(-128, 129):
            x = 2**max(d, 0) * 3**max(-e, 0)
            y = 2**max(-d, 0) * 3**max(e, 0)
            if 6*x < y or x > 4*y:
                # The corrected ratio is below 1/2 or above 4/3.
                continue
            lead_count += 1
            x *= one_b
            y *= one_a

            def check(num, den):
                # |num/den - p/q| > twice the required margin.
                assert abs(q*num-p*den)*tolerance_den > 2*q*den

            # For fixed denominator, check the bracketing numerators.
            for numerator_list, denominator_list in ((a2, (one_b,)), (a1, b1)):
                for v in denominator_list:
                    den = y*v
                    i = bisect_right(numerator_list, (p*den)//(q*x))
                    for u in numerator_list[max(i-1, 0):i+1]:
                        check(x*u, den)
                        tested += 1
            # For fixed numerator, use the bracketing denominators.
            num = x*one_a
            i = bisect_right(b2, (q*num)//(p*y))
            for v in b2[max(i-1, 0):i+1]:
                check(num, y*v)
                tested += 1
    print("Ratio", target)
    print("Leading pairs", lead_count)
    print("Truncated configurations", configurations*lead_count)
    print("Exact bracket checks", tested)


def check_placement():
    """Two protected bridges, with a lower-order payment on the upper one."""
    x0 = F(7, 13)
    radius = F(1, 2**260)
    s, t = 20, 13
    u, v = 120, 76
    r1 = x0 * 3**t / 2**s
    # E = B_1 - A_1
    r2 = (x0 * (3**v - 3**t) + 2**s) / 2**u
    for x in (x0-radius, x0+radius):
        assert abs(x*3**t-r1*2**s) < 1
        assert abs(x*3**v-r2*2**u-(x*3**t-2**s)) < 1
        assert abs(x*3**t/2**s-r1) < F(1, 2**240)
        assert abs(x*3**v/2**u-r2) < F(1, 2**100)
    # Through relative depth 79 this leaves a factor of slack for the
    # whole interval, even after truncating the tails.
    assert F(32, 2**CUT) + F(1, 2**100) < F(16, 2**79)
    verify(r1, range(21, 80), lambda d: 2**(d-4))
    verify(r2, range(21, 80), lambda d: 2**(d-4))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    for g in (2, 3):
        print("Base, groups, reduced, smallest magnitude", g, *check_groups(g))
    verify(F(P, M), range(-128, 129),
           lambda d: M*M if d <= D else min(M*M, 2**(d-8)))
    check_placement()
