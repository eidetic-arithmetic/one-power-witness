"""Exact filtered-space checks for the four-challenge marking lemma.

The triangular examples are linear models of leading scales over Q.
They do not sample power orbits. The marking lemma itself does not
need independence of the two anchors from other scales.
"""

from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import gcd
from random import Random


def unit(i):
    return ((i, 1),)


def order(row):
    return row[0][0]


def insert(basis, row):
    """Primitive integer elimination representing the rational row space."""
    row = dict(row)
    while row:
        pivot = max(row)
        if pivot not in basis:
            g = gcd(*row.values())
            if row[pivot] < 0:
                g = -g
            basis[pivot] = tuple(sorted(((i, v//g) for i, v in row.items()),
                                        reverse=True))
            return
        lead = basis[pivot]
        x, y = row[pivot], lead[0][1]
        row = {i: y*v for i, v in row.items()}
        for i, v in lead:
            row[i] = row.get(i, 0) - x*v
            if not row[i]:
                del row[i]


def span(rows, basis=None):
    result = {} if basis is None else basis.copy()
    for row in rows:
        insert(result, row)
    return result


def model(top, original, jumps):
    anchors = {i: (unit(i), tuple(sorted([(i, 1)] + jumps.get(i, []),
                                         reverse=True)))
               for i in range(top+1)}
    assert all(order(r) == i and len(dict(r)) == len(r)
               for i, pair in anchors.items() for r in pair)
    return span(unit(i) for i in original), anchors


def extend(basis, indices, anchors):
    return span((p for i in indices for p in anchors[i]), basis)


def marks(v0, anchors, extra=True):
    v1 = extend(v0, v0, anchors)
    v2 = extend(v1, v1, anchors)
    marked = set(extend(v2, v2, anchors))
    for b in sorted(v1, reverse=True):
        higher = sorted(i for i in marked if i > b)
        for length in range(min(len(higher), 3)+1):
            for selected in combinations(higher, length):
                w = extend(v1, selected, anchors)
                if extra:
                    w = extend(w, [i for i in w if i <= b], anchors)
                marked.update(i for i in w if i <= b)
    return marked


def inspect(v0, anchors, marked, slots):
    d = v0
    left = list(slots)
    while True:
        active = {order(p) for p in left if order(p) in d}
        if not active:
            break
        d = extend(d, active, anchors)
        left = [p for p in left if order(p) not in active]
    assert set(d) <= marked
    out = []
    for g in set(span(left, d)) - marked:
        lo = max(i for i in d if i < g)
        hi = min((i for i in d if i > g), default=len(anchors))
        group = [p for p in left if lo < order(p) < hi]
        gap_scales = set(span(group))
        out.append((g, lo, hi, len(group), gap_scales))
    return out


def verify(v0, anchors, counts):
    marked = marks(v0, anchors)
    powers = [r for i in sorted(marked) for r in anchors[i]]
    for size in range(1, 4):
        for slots in combinations_with_replacement(powers, size):
            counts["tuples"] += 1
            for g, lo, hi, length, scales in inspect(v0, anchors, marked, slots):
                assert length >= 2 and g in scales
                assert min(scales) > lo and max(scales) < hi
                counts["passive hits"] += 1
                counts[f"group of {length}"] += 1


def counterexamples():
    # An order-eight anchor must be inserted after crossing twelve.
    v0, a = model(24, [0, 12, 24], {
        24: [(23, 1)], 23: [(22, 1)], 22: [(21, 1)],
        21: [(8, 1), (2, 1)], 8: [(7, 1)],
    })
    slots = a[21] + (a[8][1],)
    small, full = marks(v0, a, False), marks(v0, a)
    assert {8, 21} <= small and 7 not in small and 7 in full
    assert any(g == 7 and n == 1 for g, _, _, n, _ in inspect(v0, a, small, slots))
    assert not inspect(v0, a, full, slots)

    # With four marked slots and one passive slot, the span has two
    # visible interior scales, a new one at twenty and a descent to five.
    v0, a = model(32, [0, 12, 24, 32], {
        32: [(19, 1)], 24: [(23, 1)], 23: [(22, 1)],
        22: [(21, 1)], 21: [(20, 1)], 19: [(5, 1)],
    })
    full = marks(v0, a)
    assert {19, 21} <= full and 20 not in full
    hits = inspect(v0, a, full, a[21]+a[19])
    assert (20, 12, 24, 4, {5, 19, 20, 21}) in hits
    print("Extra marking required at 7. Four marked slots can descend from (12,24).")
    return v0, a


if __name__ == "__main__":
    counts = Counter()
    verify(*counterexamples(), counts)
    rng = Random(417)
    for case in range(16):
        top = 12 + case % 7
        # A long descent and a mixture of correlated lower errors.
        jumps = {}
        for i in range(2, top+1):
            choices = [i-1] if case % 4 == 0 else rng.sample(range(1, i), min(2, i-1))
            jumps[i] = [(u, rng.choice((-2, -1, 1, 2))) for u in choices]
        v0, a = model(top, [0, top//2, top], jumps)
        verify(v0, a, counts)
    assert counts["group of 2"] and counts["group of 3"]
    print(dict(counts))
