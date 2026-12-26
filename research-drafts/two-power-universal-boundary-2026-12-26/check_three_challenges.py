#!/usr/bin/env python3
"""Exact stress tests for three-challenges.tex, using only the Python library.

The finite tests cover the center algebra, the crossing rule, preservation
of all single-slot comparisons after compression, and a protected interval.
They do not implement the decision procedure.
"""
from fractions import Fraction as F
from itertools import product


def sgn(x):
    return (x > 0) - (x < 0)


def centers():
    tested = 0
    vanished = 0
    for a, b in ((2, 3), (6, 4)):
        for d, e, k in product(range(-2, 10), range(-2, 9), range(9)):
            p, q = F(a) ** d, F(b) ** e
            for g, u in product((a, b), (-2, -1, 1, 3)):
                f = 1 + u * F(g) ** -k
                if f <= 0:
                    # Zero leaves just one base. Negative reverses the sign.
                    vanished += f == 0
                    continue
                target = p / q * (f if g == a else 1 / f)
                for ratio in (target, target * F(7, 8), target * F(9, 8)):
                    if g == a:
                        total = p - q * ratio + u * F(a) ** (d-k)
                    else:
                        total = p - q * ratio - u * F(b) ** (e-k) * ratio
                    assert sgn(total) == sgn(target - ratio)
                    # Changing reference anchors multiplies distances by
                    # b^{t'-t} a^{s-s'}, even for negative offsets.
                    shift = F(a) ** -2 * F(b) ** 3
                    transported = F(a) ** (d-2) * F(b) ** (3-e)
                    transported *= f if g == a else 1 / f
                    assert transported == target * shift
                    assert abs(ratio * shift - transported) == abs(ratio - target) * shift
                    tested += 1
    return tested, vanished


def crossing_rule():
    """Formal scales on a filtered rational space.

    At each positive scale j, the symbols (j,i) correspond to independent
    leading coordinates. A defect of class j need not be proportional to
    the actual a-anchor of class j. Include both crossings and in-gap
    defects, including one with a leading cancellation by an original.
    """
    original = {0, 4, 8, 12, 16}
    initial = original | {15, 14, 11}
    defects = {15: {(10, 15): 1}, 10: {(6, 10): 1},
               6: {(2, 6): 1}, 14: {(13, 14): 1},
               11: {(8, 0): 1, (5, 11): 1},
               5: {(3, 5): 1}}

    def boundary(i):
        return max(j for j in original if j < i)

    def order(v):
        return max((j for (j, _), value in v.items() if value), default=-1)

    def plus(v, w):
        return {key: v.get(key, 0) + w.get(key, 0) for key in v.keys() | w.keys()}

    marked = set(initial)
    pending = list(marked)
    while pending:
        i = pending.pop()
        if i not in defects or order(defects[i]) > boundary(i):
            continue
        extra = {key: v for key, v in defects[i].items()
                 if key not in {(j, 0) for j in original}}
        j = order(extra)
        if j >= 0 and j not in marked:
            assert j < boundary(i)
            pending.append(j)
            marked.add(j)
    assert marked - initial == {10, 6, 2, 5, 3}
    assert 13 not in marked
    tested = 0
    unmarked = 0
    for i, defect in defects.items():
        for coeffs in product((-1, 0, 1), repeat=len(original)):
            t = dict(zip(((j, 0) for j in sorted(original)), coeffs))
            for c in (-1, 0, 1):
                for m in (-1, 1):
                    u = plus(plus(t, {(i, 0): c}),
                             {key: m * value for key, value in defect.items()})
                    j = order(u)
                    if j >= 0 and j not in marked:
                        assert c == 0 and boundary(i) < j == order(defect) < i
                        unmarked += 1
                    tested += 1
    assert unmarked
    return tested, unmarked


def patterns(y, phase, base):
    """All shifts, including both infinite tails by strict dominance."""
    gamma = (-3, -1, 0, 1, 2)
    scale = F(1) if base == 2 else phase
    low = 0
    high = 0
    while 3 * scale * F(base) ** low >= min(map(abs, y)):
        low -= 1
    while scale * F(base) ** high <= max(map(abs, y)):
        high += 1
    result = set()
    for h in range(low, high + 1):
        z = scale * F(base) ** h
        vector = tuple(sgn(y_i + c*z) for y_i in y for c in gamma)
        assert 0 not in vector
        result.add(vector)
    return result


def compression():
    """Compress a set of dependent thresholds and retain both floor records."""
    phase = F(7, 10)
    y0 = (F(5, 7), F(-11, 13), F(5, 7) - F(11, 13))
    assert y0[0] + y0[1] == y0[2]
    expected = [patterns(y0, phase, base) for base in (2, 3)]
    verified = []
    for initial in (40, 320, 1600):
        for k in range(initial, initial + 200):
            candidate = [y / (1 << k) for y in y0]
            obtained = [patterns(candidate, phase, base) for base in (2, 3)]
            if obtained != expected:
                continue
            assert candidate[0] + candidate[1] == candidate[2]
            # Transporting to the original representatives multiplies the
            # smallest magnitude by 2^k. Only the sets of sign vectors matter.
            assert min(map(abs, y0)) == (1 << k) * min(map(abs, candidate))
            verified.append(k)
            break
    assert len(verified) == 3
    return verified, tuple(map(len, expected))


def protected_interval():
    """A full continuum of phases, all integer j and all k >= 0.

    For each h the danger is |2^h (1+u 2^-k) - phase 3^j| <= 2 or
    |2^h - phase 3^j (1+u 3^-k)| <= 2. The second factor is positive.
    Both families include a bare pair limit. We locate the nearest j
    on either side exactly and enclose the tail k > h+8 by one interval.
    """
    a2, b2 = 1024, 2187
    center = F(a2 + 4, b2)
    left, right = center - F(1, 10**10), center + F(1, 10**10)
    assert F(1, 3) < left < right < 1
    assert all(abs(b2 * phase - a2 - 4) < 1 for phase in (left, right))
    checks = 0
    first, last = 24, 100
    for h in range(first, last + 1):
        p = 1 << h

        def avoid(lower, upper):
            # Check that [left,right] 3^j misses [lower,upper] for all j.
            assert lower > 1
            q = 1
            while right * q < lower:
                q *= 3
            assert left * q > upper, (h, lower, upper, q)

        for u in (-1, 1, 2):
            for k in range(h + 9):
                a_eff = p * (1 + u * F(2) ** -k)
                b_eff = 1 + u * F(3) ** -k
                if a_eff:
                    avoid(a_eff - 2, a_eff + 2)
                    checks += 1
                if b_eff:
                    avoid((p-2) / b_eff, (p+2) / b_eff)
                    checks += 1
        # All remaining corrections are < 1 in the unnormalized interval.
        eps = F(2, 1 << (h + 9))
        assert (p + 2) * eps / (1 - eps) < 1
        avoid(p-3, p+3)
    return (first, last), checks


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    print("Center tests and zero factors:", centers())
    print("Threshold sums and unmarked cases:", crossing_rule())
    print("Compression shifts and diagram sizes:", compression())
    print("Protected range and finite corrections:", protected_interval())
