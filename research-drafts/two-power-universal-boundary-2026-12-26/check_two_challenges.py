#!/usr/bin/env python3
"""Exact finite tests for two-challenges.tex. Run with standard Python 3.

These tests check finite identities, quantified samples and a concrete
interval of phases. They do not implement the unbounded decision theorem.
"""

from fractions import Fraction as F
from itertools import product


def powers_to(base, bound):
    p = 1
    while p <= bound:
        yield p
        p *= base


def sign(t):
    return (t > 0) - (t < 0)


def check_short_paths():
    """Section 2. A fixed power and two integer slots after row reduction.

    p = y + 2z. Vary z on its residue class, keeping p fixed.
    Three negative tests move and one stays fixed.
    """
    a_powers = set(powers_to(2, 100_000))
    b_powers = set(powers_to(3, 100_000))
    length = 32
    checks = 0
    steps = (6, 3, 12)  # absolute steps on increasing z by 3
    assert sum((step * length + 1).bit_length() for step in steps) < length
    for p, offset, residue in product(sorted(a_powers)[:8], range(-8, 9), range(3)):
        for lo, hi in [(-3, 8), (-100, 200), (-41, 51), (15, 15), (5, 3)]:
            def tests(z):
                y = p - 2 * z
                return (y + offset not in a_powers
                        and z - offset not in b_powers
                        and y - 2 * z + 3 * offset not in b_powers
                        and y + 2 * z - offset not in a_powers)

            path = list(range(lo + (residue - lo) % 3, hi + 1, 3))
            direct = any(tests(z) for z in path)
            if len(path) >= length:
                reduced = p - offset not in a_powers
                assert reduced == any(tests(z) for z in path[:length])
            else:
                reduced = any(tests(z) for z in path)
            assert direct == reduced
            checks += 1
    return checks


def check_one_slot():
    """Section 3. Exhaust every occupied sign cell, including isolated cuts."""
    checks = 0
    for base, x, p, y in product((2, 3, 4, 6), range(-7, 8),
                                 powers_to(2, 128), powers_to(3, 150)):
        rows = [(x, 1), (p - y, -2), (x - p, 3), (p - 1, 0),
                (p - 2 * y + x, -1), (-x - p - y, 2)]
        grid = list(powers_to(base, 4000))

        def cell(q):
            return tuple(sign(u + v * q) for u, v in rows)

        samples = {1}
        for u, v in rows:
            if v and F(-u, v) > 0:
                cut = F(-u, v)
                assert cut < grid[-1]
                i = max([0] + [j for j, q in enumerate(grid) if q <= cut])
                samples.update(grid[max(i-1, 0):i+2])
        assert {cell(q) for q in grid} == {cell(q) for q in samples}
        checks += 1
    return checks


def check_generic_cells():
    """Section 3. Classify all pairs for one family of mixed tests."""
    low = 1 << 18
    high = 1 << 58
    last = 1 << 1044
    scales = [1, low, high, last]
    thresholds = [-high, low, -1, 0, 1, -low, high, last, -last]
    slopes = [(1, -1), (2, -3), (-1, 2), (2, 0), (0, 1), (-2, -1)]
    counts = dict(near=0, generic=0, exceptional=0)
    ratio = 512

    def gap(x):
        if any(x <= s * ratio and s <= ratio * x for s in scales):
            return None
        return max(s for s in scales if s < x)

    for a, b in [(2, 3), (2, 2), (6, 4)]:
        # The second range includes 2^1054 close to 3^665.
        def selected(base):
            return [x for x in powers_to(base, 1 << 1060)
                    if x <= (1 << 112) or x >= last]

        for p, q in product(selected(a), selected(b)):
            gp, gq = gap(p), gap(q)
            if gp is None or gq is None:
                counts['near'] += 1
                continue
            if gp == gq and any(0 < abs(c * p + d * q) <= gp for c, d in slopes):
                assert a != b
                counts['exceptional'] += 1
                continue
            for t, (c, d) in product(thresholds, slopes):
                exact = sign(t + c * p + d * q)
                if gp == gq:
                    approx = t if abs(t) > gp or c * p + d * q == 0 else c * p + d * q
                else:
                    approx = max([t, c * p, d * q], key=abs)
                assert exact == sign(approx)
            counts['generic'] += 1
    assert all(counts.values()), counts
    return counts


def locate_power3(value):
    """Return the least power of three at least value, with its exponent."""
    q, j = 1, 0
    while q < value:
        q *= 3
        j += 1
    return q, j


def disjoint_bridges(a_lo, a_hi, width, left, right):
    """Return whether all strips miss the *whole* closed rational interval.

    The phase coordinate is lambda = 3^{-z}. For each h and slope u/v
    the interval (u/v) 3^j [left, right] must avoid 2^h +- width.
    We locate the first j with right endpoint reaching the lower bound.
    All smaller and all larger j are thereby covered, including j < 0.
    """
    assert F(1, 3) < left < right < 1
    assert (1 << a_lo) - width > 4
    for u, v in [(1, 1), (2, 3), (5, 4)]:
        power = 1
        for h in range(a_lo, a_hi + 1):
            lower = v * ((1 << h) - width)
            upper = v * ((1 << h) + width)
            while power * u * right.numerator < lower * right.denominator:
                power *= 3
            if power * u * left.numerator <= upper * left.denominator:
                return False
    return True


def check_placement():
    """Sections 4 and 5. A marked anchor and two linked lower errors."""
    a1, b1 = 4, 9
    s2 = 10
    a2 = 1 << s2
    b2, t2 = locate_power3(a2 + a1)
    # The second error targets A1. The third targets A2+B1.
    target = F(a2 + a1, b2)
    b3, t3 = 1, 0
    for s3 in range(40, 50_000):
        a3 = 1 << s3
        while b3 < a3 + a2 + b1:
            b3 *= 3
            t3 += 1
        center = F(a3 + a2, b3 - b1)
        if abs(center - target) >= F(1, 2 * b2):
            continue
        radius = F(1, 4 * b3)
        left, right = center - radius, center + radius
        if not (F(1, 3) < left < right < 1):
            continue
        for phase in (left, right):
            assert abs(b2 * phase - a2 - a1) < 1
            assert abs(b3 * phase - a3 - a2 - b1 * phase) < 1
            assert F(4, 5) < b1 * phase / a1 < F(6, 5)
        # All points obey the same inequalities by affinity.
        final = 2 * s3 + 20
        h0 = 3
        if not disjoint_bridges(s2 + 13, s3 - 3, h0 * a2, left, right):
            continue
        if not disjoint_bridges(s3 + 13, final, h0 * a3, left, right):
            continue
        # For three slopes C0 = 24 suffices since log(3) > 1/2.
        # log_3(right/left) >= (right-left)/3.
        assert 24 * h0 * F(a3, 1 << final) < (right - left) / 30
        return (s2, t2), (s3, t3), final
    raise AssertionError("no protected interval in this finite search")


def check_three_slots():
    """Section 7. All pair strips miss and the three-term strip hits."""
    slopes = [F(1), F(2), F(3, 2), F(2, 3), F(4, 5)]
    out = []
    for k in range(3, 7):
        q = 1
        for n in range(3 * k + 1, 80_000):
            p = 1 << n
            z, s = p >> k, p >> (2 * k)
            while q <= p - z - 2 * s:
                q *= 3
            if not s < p - q - z < 2 * s:
                continue
            for u, v in product((p, q, z), repeat=2):
                if u != v:
                    assert all(abs(u - c * v) > 3 * s for c in slopes)
            out.append((k, n))
            break
    assert len(out) == 4
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that the assertions are enabled.")
    print("Short paths:", check_short_paths())
    print("One-slot sign diagrams:", check_one_slot())
    print("Two-slot diagrams:", check_generic_cells())
    print("Linked placements and final protected depth:", check_placement())
    print("Three-slot exceptions (k, n):", check_three_slots())
