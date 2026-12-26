#!/usr/bin/env python3
"""Rational stress test for four successive cuts with two fixed slots."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

BASES = (2, 3, 2, 3)
SHIFTS = (0, -1, -5, -8, -11, -14, -17, -23, -32, -39, -51, -62, -70, -79, -90)
CUTS = (6, 15, 29, 48)
TRANSLATION = {2: 1054, 3: 665}
COMMON = 35 * 2**1200 * 3**760


def integral(q):
    n = q * COMMON
    assert n.denominator == 1
    return n.numerator


class Model:
    def __init__(self, ratio, depth):
        self.grid = {}
        for g in (2, 3):
            for h in SHIFTS:
                for j in (h, h-TRANSLATION[g]):
                    self.grid[g, j] = integral((1 if g == 2 else ratio)*F(g)**j)
        self.tiny = integral(F(5, 7*2**depth))
        self.one = COMMON
        self.two = self.one + self.grid[3, -8]
        self.three = self.two + self.grid[2, -17]

    def signs(self, shifts):
        a, b, c, d = (self.grid[g, h] for g, h in zip(BASES, shifts))
        z = self.tiny
        rows = (
            z-a+b-c+d, 3*z+a-b+c-d, z-a, z-b, z-c, z-d,
            self.one+z-a-b+c-d, self.two+z-a-b-c+d,
            self.three+z-a-b-c-d, self.three-2*z-a-b-c+d,
            a-b+c-d, a+b-c-d, a-b, c-d, a-c, b-d,
        )
        assert 0 not in rows[:10]
        return tuple((v > 0)-(v < 0) for v in rows)


def test():
    rn = F(4, 5)
    ro = rn*F(3**665, 2**1054)
    new, old = Model(rn, 70), Model(ro, 70+1054)
    counts, changes = Counter(), Counter()
    for shifts in product(SHIFTS, repeat=4):
        order = sorted(range(4), key=shifts.__getitem__, reverse=True)
        out = list(shifts)
        frozen = 4
        for j, i in enumerate(order):
            if shifts[i] < -CUTS[j]:
                frozen = j
                for v in order[j:]:
                    out[v] -= TRANSLATION[BASES[v]]
                break
        target = new.signs(shifts)
        obtained = old.signs(out)
        assert target == obtained, (shifts, out, target, obtained)
        counts[frozen] += 1
        changes[frozen] += old.signs(shifts) != target
    assert all(changes[i] > 0 for i in range(4)) and changes[4] == 0
    print("Frozen slot counts", counts)
    print("Required shift changes", changes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    test()
