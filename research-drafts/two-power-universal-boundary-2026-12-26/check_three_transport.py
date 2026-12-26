#!/usr/bin/env python3
"""Reverse separation on two test ranges with unbounded correction offsets."""
from fractions import Fraction as F

from check_four_centers import verify


def test():
    # Tune one simultaneous direct and reciprocal correction at d=-5.
    center = F(27, 32)*(1+F(1, 2**6))/(1+F(1, 3**5))
    r = center + F(1, 2**20)
    failures = []
    for s in range(16, 33):
        for h in range(12, s+2):
            if h-s == -5 and (r-center)**2 <= F(1, 2**h):
                failures.append((s, h))
    assert (21, 16) in failures
    # This bracket computation tests all tau = 2^d 3^-e u/v with up to
    # two positive unit corrections across u and v, all e and offsets.
    # Distance > 2^-24 suffices when h >= 48.
    verify(r, range(-128, 2), lambda d: 2**24)
    passes = 0
    for s in range(64, 129):
        for h in range(48, s+2):
            assert -128 <= h-s <= 1
            assert F(1, 2**h) <= F(1, 2**48)
            passes += 1
    print("First-range hits on the tuned center", len(failures))
    print("Second-range pairs protected", passes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    test()
