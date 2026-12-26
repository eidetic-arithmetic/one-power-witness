#!/usr/bin/env python3
"""Finite exact checks for budgets.tex, independent of the asymptotic proof."""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def greedy():
    # Check every nonempty prefix of 15 binary digits against all
    # seven budgets including the empty sum. Repetitions in the list
    # of chosen exponents are impossible for the greedy binary rule.
    powers = [2**i for i in range(15)]
    counts = [0]*7
    for x in range(2**15):
        remainder = x
        accepted = [x == 0]
        for _ in range(6):
            accepted.append(remainder in powers)
            if remainder > 0:
                remainder -= powers[bisect_right(powers, remainder)-1]
        for m, yes in enumerate(accepted):
            assert yes == (x.bit_count() == m)
            counts[m] += yes
    assert counts == [comb(15, m) for m in range(7)]
    print("Greedy sums, lengths 0 to 6:", *counts)


def uniform_count():
    # Finite stress test of deleting subsums against one fixed
    # representation. All choices of deletion order are allowed.
    powers = (tuple(2**i for i in range(6)),
              tuple(3**i for i in range(5)),
              tuple(-2**i for i in range(6)))
    vectors = sorted(product(*powers), key=sum)
    def reductions(terms):
        for size in range(1, len(terms)+1):
            for inds in combinations(range(len(terms)), size):
                if sum(terms[i][1] for i in inds) == 0:
                    yield tuple(v for i, v in enumerate(terms) if i not in inds)
    seen = set()
    leaves = 0
    for index, fixed in enumerate(vectors):
        contributions = {sum(t) for i in range(4)
                         for t in combinations(fixed, i)}
        for new in vectors[index:]:
            if sum(new)-sum(fixed) > 4:
                break
            stack = [tuple([(True, x) for x in new] +
                           [(False, -x) for x in fixed])]
            seen.clear()
            while stack:
                current = stack.pop()
                if current in seen:
                    continue
                seen.add(current)
                total = sum(v for is_new, v in current if is_new)
                assert sum(new)-total in contributions
                assert sum(v for _, v in current) == sum(new)-sum(fixed)
                children = list(reductions(current))
                if children:
                    stack.extend(children)
                else:
                    leaves += 1
                    # No old or new power occurs in a zero subsum.
                    assert (not current) == (sum(new) == sum(fixed))
    print("Terminal deletions, with duplicates across pairs:", leaves)


def calibration():
    checked = 0
    for b in (2, 3, 4, 6, 10, 15):
        for length in range(1, 21):
            A = b**length
            if A < 100:
                continue
            T = F(1, 10**8*b*A)
            W = T/10**7
            for offset, sign in product((1, 2), (-1, 1)):
                L = 1 + offset*T
                for i in range(length+1):
                    scale = b**i
                    delta = L - scale
                    assert scale*(T-W) <= delta <= scale*(2*T+W)
                    assert F(1, 2) <= L <= 2*A
                    checked += 1
                    if i < length:
                        L = b*L + sign*W
                assert A <= L <= A + F(1, 10**5)
                assert A*T <= F(4, 10**5)
                # A precision violating the conclusion must miss the
                # endpoint, even allowing the most favorable error.
                T_bad = F(5, 10**5*A)
                L = 1 + T_bad
                for _ in range(length):
                    L = b*L - T_bad/10**7
                assert L > A + F(1, 10**5)
    print("Calibration states with endpoint errors:", checked)


def tests():
    # Normalized units with the A-reference on one grid and
    # its lower neighbor A-T on the other. Both grids allow
    # arbitrary integer shifts, by using a large enough unit.
    checked = 0
    for a, b in ((2, 3), (3, 2), (4, 6), (10, 15), (15, 10)):
        A = b**32
        T = F(1, 10**8*b*A)
        for u, v in product(range(15), repeat=2):
            N = a**u*b**v
            if N > 2*A:
                continue
            for drift in (-T/100, T/100):
                L = F(A, N)+drift
                if L < F(1, 2):
                    continue
                for base, ref, answer in ((a, A-T, v == 0), (b, A, u == 0)):
                    power = F(ref*base)
                    while power > L+3*T:
                        power /= base
                    assert (power >= L-3*T) == answer
                    checked += 1
    print("Counter decisions with extremal drift:", checked)


def slot_costs():
    # Parameter closures for the two reductions, including each
    # guarded floor. Lowercase v means the upper neighbor of F.
    def closure(word, deps):
        answer = set(word)
        for c in word:
            answer |= closure(deps.get(c, ""), deps)
        return answer
    slots = set("vGHPJQYVXUZpq")
    one = {"A": "J", "K": "AP", "T": "AQ", "P": "A", "Q": "A",
           "W": "T", "R": "MG", "G": "M", "M": "H"}
    two = {"T": "P", "W": "T", "M": "v", "G": "M", "R": "MG"}
    costs1 = [len(closure(word, one) & slots) for word in
              ("AKTR", "AGVX", "AYVXUZ", "AWYVUZ", "ARYVX", "AKYVXq",
               "ATYVXp", "RYVXZ")]
    costs2 = [len(closure(word, two) & slots) for word in
              ("TR", "GVX", "YVXUZ", "WYVUZ", "RYVX", "WYVX", "TYVXp",
               "TYVXq")]
    assert costs1 == [5, 5, 6, 6, 6, 6, 6, 6]
    assert costs2 == [3, 4, 5, 5, 5, 4, 5, 5]
    print("Slots after one integer:", *costs1)
    print("Slots after two powers:", *costs2)


if __name__ == "__main__":
    greedy()
    uniform_count()
    calibration()
    tests()
    slot_costs()
