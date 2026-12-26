#!/usr/bin/env python3
"""Rational interval checks for five-challenges.tex, excluding unbounded placement."""
from fractions import Fraction as F
from itertools import product

BASES = [(3, 2), (2, 3), (6, 4), (4, 6), (12, 18)]
STATES = 5
C = (STATES + 1) * 10**6


def calibration():
    """Propagate every possible error through the closed intervals, K=1."""
    tested = passed = 0
    for b in (2, 3, 4, 6, 18):
        for target, exponent in product(range(1, 14), range(1, 17)):
            ratio = b**target
            t = F(1, b**exponent)
            if 100 * t > 1:
                continue
            w = t / C
            low, high = 1 + t - w, 1 + t + w
            for step in range(1, 17):
                low = max(F(1, 2), b * low - w)
                high = min(2 * ratio, b * high + w)
                feasible = max(low, ratio + 1 - w) <= min(high, ratio + 1 + w)
                assert feasible == (step == target == exponent)
                if feasible:
                    assert ratio * w <= F(2, C)
                    passed += 1
                tested += 1
    return tested, passed


def floor_test(base, reading, anchor):
    value = anchor / base
    selected, actual = [], False
    while value <= reading + F(1, 8):
        if reading + F(1, 8) < base * value:
            selected.append(value)
        actual |= abs(reading - value) <= F(1, 8)
        value *= base
    assert len(selected) == 1
    assert actual == (selected[0] >= reading - F(1, 8))
    return actual


def drift_and_zeros():
    """Walk over the grid once per state, allowing adversarial errors."""
    tested = 0
    for a, b in BASES:
        side = 10
        grid = [(u, v) for u in range(side)
                for v in (range(side) if u % 2 == 0 else reversed(range(side)))]
        path = [(state, u, v) for state in range(STATES)
                for u, v in (grid if state % 2 == 0 else reversed(grid))]
        assert len(set(path)) == len(path)
        ratio = 1
        while ratio < (a*b)**(side-1):
            ratio *= b
        w = F(1, ratio * C)
        low, high, previous = F(1), F(1), 1
        for state, u, v in path:
            n = a**u * b**v
            mu = F(n, previous)
            assert mu in (a, b, F(1, a), F(1, b), 1)
            low, high = low * mu - w, high * mu + w
            previous = n
            assert F(1, 2) <= low <= high <= 2 * ratio
            assert low / n >= 1 - 4 * STATES * w
            assert high / n <= 1 + 4 * STATES * w
            assert n - F(1, 100) <= low <= high <= n + F(1, 100)
            for reading in (low, high):
                assert floor_test(b, reading, F(1)) == (u == 0)
                for anchor in (1 - w, 1 + w):
                    assert floor_test(a, reading, anchor) == (v == 0)
                    tested += 1
    return tested


def decoder():
    """Enumerate raw address guards using actual powers and competing labels."""
    labels = [F(p+1, p) for p in (5, 7, 11, 13)]
    m = 101
    assert all(m * abs(x-y) > 1 for x, y in product(labels, repeat=2) if x != y)
    counts = dict(outside=0, selected=0, bad_reading=0)
    y, v = 1, 1
    for _ in range(1800):
        y *= 2
        while v <= y:
            v *= 3
        assert y < v <= 3 * y
        hits = []
        for label in labels:
            g = m * (v - label * y)
            if g >= 1 and 2 * g <= y:
                hits.append(g)
        assert len(hits) <= 1
        if not hits or hits[0] < 2**19:
            counts['outside'] += 1
            continue
        g = hits[0]
        pointer = 1 << ((g.numerator // g.denominator).bit_length()-1)
        a = pointer // 8
        k, t = a // 128, a // 128**2
        assert 100 * t <= k and a * t == k**2
        candidates = [1 << i for i in range(y.bit_length())
                      if (1 << i) <= g < (2 << i)]
        assert candidates == [pointer]
        d = g - pointer
        accepted = 2 * d >= k and d <= 2 * a
        expanded = all(2 * (g-x) >= k and g-x <= 2*a for x in candidates)
        assert accepted == expanded
        counts['selected' if accepted else 'bad_reading'] += 1
    assert all(counts.values())
    return counts


def label_separation():
    total = 0
    for a, b in BASES:
        labels = [F(p+1, p) for p in (19, 23, 29)]
        m = 1009
        assert all(m * abs(x-y) > 1 for x, y in product(labels, repeat=2) if x != y)
        for u in range(-32, 33):
            if not u:
                continue
            for v in range(-66, 67):
                factor = F(a)**v * F(b)**-u
                if not F(1, 4) <= factor <= 4:
                    continue
                for x, y in product(labels, repeat=2):
                    difference = m * (x * factor - y)
                    assert difference and difference.numerator % m == 0
                    assert difference.denominator % m != 0
                    for q in range(1, 17):
                        assert difference != F(1, b**q)
                        total += 1
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    print("Calibration lengths tested and accepted:", calibration())
    print("Adversarial interval endpoint cases:", drift_and_zeros())
    print("Actual address decoder:", decoder())
    print("Label and pointer comparisons:", label_separation())
