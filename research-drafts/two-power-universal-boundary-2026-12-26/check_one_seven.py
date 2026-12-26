#!/usr/bin/env python3
"""Exact finite checks for one-seven.tex.

The register test uses prescribed normalized scales. The address test uses
actual powers of 2 and 3 and chooses rational label values to realize those
readings. It exhausts the shortened gate, including unrelated powers.
Neither test approximates the asymptotic placement argument.
"""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from itertools import product


def register():
    count = 0
    for a, b in ((2, 3), (3, 2), (4, 6), (10, 15), (15, 10)):
        for length in range(1, 17):
            c = 10**8*b
            t = F(1, 100*b**(length+1))
            w = t/c
            for dr, dp in product((-1, 1), repeat=2):
                reading = 1 + t + dr*w
                for i in range(length+1):
                    assert abs(reading-b**i) < F(1, 32*b)
                    assert abs(reading-b**i*(1+t)) <= 2*w*b**i
                    count += 1
                    reading = b*reading + dp*w
                # Larger errors cannot skip a b-power at the first bad step.
                too_large = F(1, 2*b**length)
                if too_large <= F(1, 100*b):
                    i = 0
                    while b**i*too_large <= F(1, 32*b):
                        i += 1
                    assert i <= length and b**i*too_large <= F(1, 32)
                    assert b**i*too_large*(1+3*F(1, c)) < F(1, 16)
    print("Calibration states", count)


def addresses():
    a, b = 3, 2
    B = 2**25
    Q = 2**38
    T = F(1, 100*b**9)
    A = Q + T
    lower = B*A
    C = 4
    # One label per occurrence in this finite test, including both
    # branches of the counter tests and all five incoming multipliers.
    incoming = [1]+[b]*8 + [1, a, b, F(1, a), 1, F(1, b), 1]
    readings = [b**i*(1+T) for i in range(9)] + [1, a, a*b, b, b, 1, 1]
    assert len(incoming) == len(readings)
    reset = 9
    edges = [(i-1, i) for i in range(1, len(readings)) if i != reset]
    twos = [2**i for i in range(1300)]
    threes = [3**i for i in range(1000)]
    planted = {}
    labels = []
    advance = B*Q
    for i, (mu, reading) in enumerate(zip(incoming, readings)):
        for Y in twos[bisect_right(twos, B*advance):]:
            V = threes[bisect_right(threes, Y)]
            lam = F(V)/(Y + mu*advance + reading)
            if F(11, 10) < lam < F(29, 10) and all(
                    abs(lam-j) > F(1, 100) for j in labels):
                break
        else:
            raise AssertionError("Need a larger finite address range")
        labels.append(lam)
        planted[Y] = (i, V, advance)
        advance = Y
    upper = advance*B
    assert upper < twos[-1] < threes[-1]
    selected = {}
    near = []
    attempts = pairs = 0
    for Y in twos[bisect_left(twos, lower):bisect_right(twos, upper)]:
        V = threes[bisect_right(threes, Y)]
        attempts += 1
        for i, lam in enumerate(labels):
            ratio = (V/lam-Y)/incoming[i]
            if lower/2 <= ratio <= F(b*Y, B):
                X = twos[bisect_right(twos, ratio)-1]
                reading = incoming[i]*(ratio-X)
                if lower/2 <= X <= F(Y, B) and 0 < reading <= A:
                    assert Y not in selected
                    selected[Y] = (i, V, X)
                    assert reading == readings[i]
        for j, i in edges:
            mu, nu = incoming[i], incoming[j]
            x = (V/labels[i]-Y)/mu
            tol = C*A/mu
            # Necessary bounds on U from Z in [BA/2,U/B].
            lo = max(lower/2, (x-tol+nu*lower/2)*labels[j])
            hi = min(F(a*Y, B), (x+tol)/(1/labels[j]-F(nu, B)))
            pairs += 1
            for U in threes[bisect_left(threes, lo):bisect_right(threes, hi)]:
                lo_z = max(lower/2, (U/labels[j]-x-tol)/nu)
                hi_z = min(F(U, B), (U/labels[j]-x+tol)/nu)
                for Z in twos[bisect_left(twos, lo_z):bisect_right(twos, hi_z)]:
                    err = V/labels[i]-Y-mu*U/labels[j]+mu*nu*Z
                    assert abs(err) <= C*A
                    assert Y in planted and planted[Y][:2] == (i,V)
                    X = planted[Y][2]
                    assert planted[X] == (j,U,Z)
                    assert err == readings[i]-mu*readings[j] == 0
                    near.append((j, i))
    assert selected == planted and near == edges
    print("Addresses, selections, address-edge pairs, short hits",
          attempts, len(selected), pairs, len(near))


def queries():
    # Every named quantity has a unique transitive query closure.
    deps = {
        "D": "v", "A": "DJ", "M": "DH", "K": "AP", "T": "AQ",
        "R": "MG", "W": "T", "v": "", "H": "D", "J": "D",
        "G": "M", "P": "A", "Q": "A",
    }
    def close(nodes):
        out = set(nodes)
        for i in nodes:
            out |= close(deps.get(i, ""))
        return out
    # Lowercase v is V_*. Lowercase p and q denote an extra pure
    # test of the a- and b-grid respectively. Use L for address Y.
    a_slots = set("vHPVUp")
    b_slots = set("JQGLXZq")
    assert not (a_slots & b_slots)
    tests = ("AKTRp", "AKTRq", "AGVX", "ALVXUZ", "AWLVUZ",
             "AKWLVX", "ARLVX", "AKLVXp", "AKLVXq")
    profiles = []
    for test in tests:
        slots = close(test)
        profile = (len(slots & a_slots), len(slots & b_slots))
        assert max(profile) <= 4 and sum(profile) <= 7
        profiles.append(profile)
    print("Query profiles", profiles)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    register()
    queries()
    addresses()
