#!/usr/bin/env python3
"""Exact finite parts of the comparison arity dichotomy."""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import product


def graphs():
    count = largest = 0
    for n in range(1, 4):
        edges = list(product(range(1,n+1), repeat=2))
        for indicators in product((False, True), repeat=n*n):
            wanted = {e for e, enabled in zip(edges, indicators) if enabled}
            text = [0]
            for i in range(1, n+1):
                text.extend([i, 0])
            for u, v in sorted(wanted):
                text.extend([u, v, 0])
            # Deliberately leave gaps in the address order.
            active = [i*i + 2 for i in range(len(text))]
            interval = list(range(active[0], active[-1]+1))
            readers = dict(zip(active, text))
            ordered = [readers[y] for y in interval if y in readers]
            got = {(u, v) for l, u, v, r in
                   zip(ordered, ordered[1:], ordered[2:], ordered[3:])
                   if l == 0 == r and u and v}
            assert wanted == got
            count += 1
            largest = max(largest, len(ordered))
    print("Directed graphs and maximum padded word length", count, largest)


def binary():
    checked = 0
    for a, b in ((2, 3), (3, 2), (4, 6), (6, 4), (15, 10)):
        powers = [a**i for i in range(600)]
        B = [b**j for j in range(128)]
        for lam in (F(1), F(1, 7), F(16, 27), F(10)):
            H = 0
            while not (lam*b**H > b and lam < b**H):
                H += 1
            for j in range(len(B)-1):
                floor_j = bisect_right(powers, B[j])-1
                assert powers[floor_j] <= B[j] < powers[floor_j+1]
                for i in range(floor_j, bisect_right(powers, B[j+1])):
                    if not B[j] <= powers[i] < B[j+1]:
                        continue
                    scaled = F(powers[i], B[j])
                    phase = F(B[j], powers[floor_j])
                    assert scaled == a**(i-floor_j)/phase
                    for t, value in enumerate(B):
                        if t > j + H:
                            answer = -1
                        elif t < j-H:
                            answer = 1
                        else:
                            target = lam*F(b)**(t-j)
                            answer = (scaled > target)-(scaled < target)
                        actual = lam*value
                        assert answer == (powers[i] > actual)-(powers[i] < actual)
                        checked += 1
    print("Binary block comparisons", checked)



def profiles():
    rows = hits = longest = 0
    for a, b in ((2, 3), (3, 2), (4, 6), (6, 4), (15, 10)):
        grid = [b**i for i in range(150)]
        others = [a**i for i in range(350)]
        for lam, eta, const, weak in product(
                (F(1), F(5, 7), F(2187, 1792)), (1, -1), (-3, 1), (False, True)):
            data = []
            observed = set()
            # Since X is integral, floor the exact threshold, handling
            # strictness by subtracting one from the numerator.
            for Y in grid:
                u = int(eta)*lam.denominator
                v = const*lam.denominator-int(eta)*lam.numerator*Y-int(not weak)
                cuts = [bisect_right(grid, (u*V+v)//lam.denominator)-1
                        for V in others]
                observed.update(cuts)
                if data:
                    assert all(eta*(x-y) <= 0 for x, y in zip(cuts, data[-1]))
                data.append(cuts)
                rows += 1
            xclass = [sum(t < i for t in observed) for i in range(len(grid))]
            nearby = [[t for t in row if 1 <= t <= j-3] for j,row in enumerate(data)]
            for k in range(1, 120):
                word = []
                for j in range(k+5, len(grid)-1):
                    letters = [t for t in nearby[j] if k <= t <= k+2]
                    assert len(letters) <= 1
                    if not letters:
                        continue
                    i = letters[0]
                    assert xclass[i]+1 == xclass[i+1]
                    assert data[j-1] != data[j] != data[j+1]
                    word.append(i-k)
                    hits += 1
                longest = max(longest, len(word))
    print("Profile rows, exact readings, longest sample", rows, hits, longest)
    assert hits and longest >= 2


if __name__ == "__main__":
    graphs()
    binary()
    profiles()
