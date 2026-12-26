"""Exact checks of the sign diagrams in transport.tex, including two
unbounded negative tails. Python 3, standard library, assertions enabled.
"""

from bisect import bisect_left
from fractions import Fraction as Q
from itertools import product
from math import lcm


# First two thresholds satisfy y1=2 y0. Others have both signs.
# The last three rows test a common slot ratio, not a free replacement
# of each row's indices.
ROWS = (
    (Q(11, 13), -1, 1), (Q(22, 13), -1, 1),
    (-Q(1, 17), -1, 1), (Q(7, 19), -1, -1),
    (-Q(5, 23), 1, 0), (Q(7, 29), 0, -1),
    (Q(0), 1, -1), (Q(0), 1, -2), (Q(0), 3, -1),
)
REF = Q(5, 7)
PRESCRIBED = Q(11, 17)


def phase(k):
    u = (1 << k)*PRESCRIBED
    ll = 0
    while u >= 1:
        u /= 3
        ll += 1
    assert Q(1, 3) <= u < 1
    return u, ll


def integer_grids(rho, k, stop):
    # Finite positive representatives. The few bottom representatives
    # exhaust the signs near zero, as checked separately below.
    den = lcm(2**20, rho.denominator * 3**15,
              *(v.denominator for v, _, _ in ROWS))
    def integral(x):
        assert x.denominator == 1
        return x.numerator
    a = [integral(den * Q(2)**h) for h in range(-20, k+1)]
    b = [integral(den * rho * Q(3)**j) for j in range(-15, stop+1)
         if rho * Q(3)**j <= 2**k]
    return den, a, b, [(integral(den * v), i, j) for v, i, j in ROWS]


def check_bottom(den, a, b, rows):
    # If one slot is below this cutoff, all nonpure rows are independent
    # of it. With the other comparable, only the pure rows can change.
    cut = Q(den, 50000)
    for v, i, j in rows:
        if v:
            assert abs(v) > 10*cut
            assert min(abs(v+i*x) for x in a+b) > 10*cut
            assert min(abs(v+j*x) for x in a+b) > 10*cut
    for g in (a, b):
        assert g[0] < cut/10
    for x, y in product((a, b), repeat=2):
        def pure(u, v):
            return tuple((z > 0) - (z < 0) for z in (u-v, u-2*v, 3*u-v))
        # Generate the possible values at arbitrarily small indices.
        if x is y:
            base = x[1]//x[0]
            tail = {pure(Q(base)**d, 1) for d in range(-4, 5)}
        else:
            # Mixed equalities would require a ratio with prime support
            # in {2,3}. The shifted ratios below always have a foreign prime.
            tail = {pure(q, 1) for q in (Q(1, 4), Q(1, 2), Q(3, 2), Q(3))}
        assert tail <= {pure(u, v) for u in x if u < cut for v in y if v < cut}


def diagrams(rho, k, stop):
    den, a, b, rows = integer_grids(rho, k, stop)
    check_bottom(den, a, b, rows)
    result = []
    least = den
    for xs, ys in product((a, b), repeat=2):
        signs = set()
        for x in xs:
            # Exact bisection at each rational cut, checking both sides
            # and any equality. Holding the first slot fixed, this sees
            # every vector and the minimum distance to any nonpure zero.
            sample = {0, len(ys)-1}
            for v, i, j in rows:
                if j:
                    cut = Q(-v-i*x, j)
                    left = bisect_left(ys, cut)
                    sample.update(p for p in (left-1, left, left+1)
                                  if 0 <= p < len(ys))
            for p in sample:
                vals = [v+i*x+j*ys[p] for v, i, j in rows]
                least = min(least, *map(abs, vals[:6]))
                signs.add(tuple((z > 0) - (z < 0) for z in vals))
        result.append(signs)
    assert least > 0
    return result, Q(least, den)


if __name__ == "__main__":
    allowed, _ = diagrams(REF, 40, 40)
    print("Reference sign-vector counts", [len(z) for z in allowed])
    for start in (22, 90, 220, 480):
        k = min(range(start, 2*start), key=lambda s: abs(phase(s)[0] - REF))
        r, ll = phase(k)
        assert r.numerator % 11 == 0 and r.denominator % 17 == 0
        actual, margin = diagrams(r, k, ll+1)
        assert all(test <= full for test, full in zip(actual, allowed))
        assert margin >= Q(1, 100000)
        print("Scale", k, "all four grids fit, margin at least 1/100000")
        for c, h, j in product((1, 2, Q(1, 3)), range(0, k+1), (-8, 0, 7, ll)):
            left = 1 - c*r*Q(3)**j*Q(2)**(-h)
            right = -c*Q(3)**(j-ll)*Q(2)**(k-h) * (
                PRESCRIBED - Q(2)**(h-k)*Q(3)**(ll-j)/c)
            assert left == right and left
