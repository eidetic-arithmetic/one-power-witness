#!/usr/bin/env python3
"""Finite rational stress tests for four-window.tex.

The test moves two small coordinates at once. Their sum appears only
after a moderate shift cancels the constant in a third threshold.
Every match is simultaneous across all rows, including pure comparisons.
This tests the comparison mechanism, not the infinite transport theorem.
"""
from fractions import Fraction as F
from itertools import product

LOW = -205
HIGH = 3
D = 4
D_PRIME = 9
BASES = (2, 3)
DEN = 2**(-LOW+5) * 3**(-LOW+5) * 5 * 7 * 13 * 17


def integral(q):
    value = q * DEN
    assert value.denominator == 1
    return value.numerator


def sgn(value):
    return (value > 0) - (value < 0)


class Model:
    def __init__(self, depth, phase):
        self.powers = {base: {h: integral((1 if base == 2 else phase) * F(base)**h)
                              for h in range(LOW, HIGH+1)}
                       for base in BASES}
        self.y1 = integral(F(5, 7) * F(2)**-depth)
        self.y2 = integral(F(-11, 13) * F(2)**-depth)
        self.y3 = self.y1 + self.y2
        # The lift is t1 = 1 + y1, t2 = r/9 + y2. In particular
        # t1 + t2 - r/9 is large, but subtracting 2^0 gives y3.
        self.t1 = DEN + self.y1
        self.t2 = self.powers[3][-2] + self.y2
        self.u = self.t1 + self.t2 - self.powers[3][-2]
        assert self.u - self.powers[2][0] == self.y3 < 0
        assert self.t2 - self.powers[3][-2] == self.y2 < 0
        assert 0 < self.y1 < -self.y2 < 2 * self.y1

    def vector(self, p, q):
        vals = (self.y1 + p - q, self.y2 - p + q,
                self.y1 - p, self.y2 + q, self.y3 + p + q,
                self.u - p + q, self.u + p - q,
                self.t2 - p + q, self.t2 + p - q,
                self.t1 - p - q, self.y3 + 2*p - q)
        assert 0 not in vals
        return tuple(map(sgn, vals + (p-q, 3*p-2*q)))


def verify(old, new):
    counts = [0, 0, 0]
    moved = [0, 0, 0]
    for a, b in product(BASES, repeat=2):
        oh, ok = old.powers[a], old.powers[b]
        nh, nk = new.powers[a], new.powers[b]
        tiny = {old.vector(oh[h], ok[k]) for h in range(LOW, -D_PRIME)
                for k in range(LOW, -D_PRIME)}
        first = {h: {old.vector(oh[h], ok[k]) for k in range(LOW, -D_PRIME)}
                 for h in range(-D, HIGH+1)}
        second = {k: {old.vector(oh[h], ok[k]) for h in range(LOW, -D_PRIME)}
                  for k in range(-D, HIGH+1)}
        for h, k in product(range(LOW, HIGH+1), repeat=2):
            old_signs = old.vector(oh[h], ok[k])
            new_signs = new.vector(nh[h], nk[k])
            if max(h, k) < -D:
                case = 2
                if new_signs not in tiny:
                    return None
            elif min(h, k) < -D_PRIME:
                case = 1
                choices = first[h] if h >= -D else second[k]
                if new_signs not in choices:
                    return None
            else:
                case = 0
                if old_signs != new_signs:
                    return None
            counts[case] += 1
            moved[case] += old_signs != new_signs
    return counts, moved


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    phase = F(7, 10)
    old = Model(140, phase)
    new = Model(18, phase + F(1, 17 * 2**75))
    result = verify(old, new)
    assert result is not None
    counts, moved = result
    assert moved[0] == 0 and min(moved[1:]) > 0
    print("Depths:", 140, 18)
    print("Finite, one deep, two deep:", counts)
    print("Common shift changes needed:", moved)
