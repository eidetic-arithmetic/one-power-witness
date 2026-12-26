#!/usr/bin/env python3
"""Exact checks for the contracting register and forbidden interval.

Address labels in the finite test are chosen from the displayed readings.
The proof separately constructs a common phase for fixed labels.
"""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from itertools import product


def compilation():
    p = 31
    cases = 0
    for a, b in ((2, 3), (3, 2), (4, 6), (10, 15), (15, 2)):
        for q in (2, 3):
            assert 2 * a**(2*q) <= b**p and 2*b <= a**p
            for old in range(1, 61):
                # A block is represented by its net counter changes.
                inc = [(-1, q*p)]*old + [(p, -1)]*(q*p*old)
                groups, r = divmod(old, q)
                if groups:
                    div = [(-q, p)]*(groups-1) + [(-q-r, p)]
                    copies = p if r == 0 else p*q
                    div += [(copies, -1)]*(p*groups-1) + [(copies+r*p*p, -1)]
                else:
                    div = [(r*p*p-r, 0)]
                for blocks, expected in ((inc, old*q*p*p),
                                         (div, (old if r else old//q)*p*p)):
                    assert old+sum(u for u, _ in blocks) == expected
                    assert sum(v for _, v in blocks) == 0
                    for du, dv in set(blocks):
                        assert F(a)**(-du)*F(b)**(-dv) <= F(1, 2)
                    cases += 1
    print("Transfer routines", cases)


def error_bounds():
    tests = 0
    for a, b in ((2, 3), (3, 2), (4, 6), (10, 15)):
        s = 10*(a*b)**12
        t = F(1, 10**8*b*s)
        for g, tk in ((a, t), (b, t/2), (b, 2*t)):
            for direction in (-1, 1):
                anchor = s + direction*tk/4
                powers = [anchor*g]
                while powers[-1] > F(1, 4):
                    powers.append(powers[-1]/g)
                for u, v, sign in product(range(13), range(13), (-1, 1)):
                    reading = F(s, a**u*b**v)+sign*t/100
                    near = any(abs(z-reading) <= 2*tk for z in powers)
                    assert near == (v == 0 if g == a else u == 0)
                    tests += 1
    print("Pure-power tests", tests)


def calibration():
    crossings = 0
    for b, j, drift, first, which in product(
            (2, 3, 6, 15), range(1, 21), (-1, 1), (1, 2), (F(1, 2), F(2))):
        t = F(1, 10**9*b**(j+1))
        k = which*t
        delta = first*k
        i = 0
        while delta < F(1, 10**5*b):
            assert 2*(b**i+delta)*t < F(1, 1000)
            delta = b*delta + drift*t/10**6
            i += 1
        assert i >= 1 and delta < F(1, 100)
        crossings += 1
    print("First forbidden crossings", crossings)


def queries():
    deps = dict(D="v", A="DJ", M="DH", K="AP", T="AQ", R="MG",
                H="D", J="D", G="M", P="A", Q="A")
    def close(keys):
        out = set(keys)
        for x in keys:
            out.update(close(deps.get(x, "")))
        return out
    # v is V_*, q and p are the extra b- and a-power respectively.
    b_slots, a_slots = set("JQGYXZq"), set("vHPVUp")
    cases = ("AKTR", "AGVX", "AYVXUZ", "ATYVUZ", "ARYVX",
             "AKYVXq", "ATYVXp", "RYVXZ")
    found = []
    for keys in cases:
        slots = close(keys)
        assert slots-set(deps) <= b_slots | a_slots
        found.append((len(slots & b_slots), len(slots & a_slots)))
    assert found == [(3, 3), (3, 3)] + [(4, 3)]*6
    print("Query profiles", found)


def forbidden_interval():
    # Normalized R=1. Include all b-powers >= 1/4.
    B, Q, ell = 2**25, 2**38, 8
    t = F(1, 2*10**8*2**ell)
    twos = [F(2)**i for i in range(-2, 1200)]
    threes = [3**i for i in range(800)]
    previous = B*Q
    intended = {}
    labels = []
    for i in range(ell+1):
        mu = 1 if i == 0 else 2
        target = 2**i*(1+3*t/2)
        for Y in twos[bisect_right(twos, B*previous):]:
            V = threes[bisect_right(threes, Y)]
            lam = F(V)/(Y+mu*previous+target)
            if F(11, 10) < lam < F(29, 10) and all(
                    abs(lam-other) > F(1, 100) for other, _ in labels):
                break
        else:
            raise AssertionError("Need larger range")
        labels.append((lam, mu))
        intended[i] = (Y, V, previous, 2**i)
        previous = Y
    checked = hits = 0
    assert previous*B < twos[-1] < threes[-1]
    for Y in twos[bisect_left(twos, B):bisect_right(twos, previous*B)]:
        V = threes[bisect_right(threes, Y)]
        for i, (lam, mu) in enumerate(labels):
            checked += 1
            diff = V/lam-Y
            lo = max(F(B, 2), (diff-F(1, 100))/(mu+F(2, B)))
            hi = min(Y/B, (diff-F(1, 4))/mu)
            for X in twos[bisect_left(twos, lo):bisect_right(twos, hi)]:
                zlo = max(F(1, 4), diff-mu*X-F(1, 100))
                zhi = min(2*X/B, diff-mu*X)
                for Z in twos[bisect_left(twos, zlo):bisect_right(twos, zhi)]:
                    err = diff-mu*X-Z
                    assert 0 <= err < F(1, 2*10**5)
                    assert (Y, V, X, Z) == intended[i]
                    hits += 1
    assert hits == len(labels)
    print("Address-label pairs and close tuples", checked, hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    compilation()
    calibration()
    error_bounds()
    queries()
    forbidden_interval()
