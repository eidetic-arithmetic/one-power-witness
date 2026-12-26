"""Exact finite examples for one-witness.tex. No floating point operations."""

from fractions import Fraction as F
from itertools import product

R = F(283, 200)
SQ_LO = F(141421356, 10**8)
SQ_HI = SQ_LO + F(1, 10**8)
assert SQ_LO**2 < 2 < SQ_HI**2


def sign(x):
    return (x > 0) - (x < 0)


def block(i, j, coeff, lo, hi):
    """Sign and rigorous lower and upper bounds on the absolute value."""
    x = F(2)**i * coeff[0]
    y = F(3)**j * coeff[1]
    ends = (x + y*lo, x + y*hi)
    assert sign(ends[0]) == sign(ends[1])
    return sign(ends[0]), min(map(abs, ends)), max(map(abs, ends))


def shifts():
    # Each block of six slots has three consecutive powers of either base.
    # Check the complete {-1,0,1} row family at once via the collected pairs.
    triples = list(product((-1, 0, 1), repeat=3))
    sums = [[sum(u*g**k for k, u in enumerate(c)) for c in triples]
            for g in (2, 3)]
    pairs = set(product(*sums))
    assert len(pairs) == 405
    # Ordered from small to large. The remote signs really require movement.
    new = [(-811, -512), (0, 0), (243, 153)]
    old = [(-857, -541), (0, 0), (327, 206)]
    lower_upper = [F(0), F(0)]
    for level, (new_shift, old_shift) in enumerate(zip(new, old)):
        upper = [F(0), F(0)]
        wrong = 0
        for pair in pairs:
            n = block(*new_shift, pair, R, R)
            o = block(*old_shift, pair, SQ_LO, SQ_HI)
            without_move = block(*new_shift, pair, SQ_LO, SQ_HI)
            wrong += without_move[0] != n[0]
            assert n[0] == o[0]
            assert (n[0] == 0) == (pair == (0, 0))
            for h, v in enumerate((n, o)):
                if v[0]:
                    # Every nonzero block beats all possible lower blocks.
                    assert v[1] > lower_upper[h]
                upper[h] = max(upper[h], v[2])
        assert bool(wrong) == (level != 1)
        lower_upper = [x+y for x, y in zip(lower_upper, upper)]
    print(f"Three blocks. All {3**18} signed rows checked by dominance.")


def lower_copies():
    # At the top, both large slots have the same base as X. Every row
    # reduces to (integer)*X/4 plus a fixed constant and five lower terms.
    lower = list(product((2**3, 2**10), (3, 3**7), (1, 4), (3, 9), (16, 64)))
    seen = set()
    count = 0
    for i, j in product(range(-2, 5), repeat=2):
        top_coeff = 4 + 2**(i+2) - 2**(j+2)
        for p, q, r, s, t in lower:
            tail = p-q+2*r-s+t-20
            first = top_coeff*2**18 + tail
            copied = top_coeff*2**250 + tail
            assert sign(first) == sign(copied)
            if not top_coeff:
                seen.add(sign(tail))
            count += 1
    assert seen == {-1, 0, 1}
    # A large slot of the opposite base can expose an intermediate scale.
    x, y = 2**1054, 3**665
    assert x < 2*y < 3*x
    assert 10**100 < abs(x-y) < x//1000
    print(f"Copied {count} lower comparisons. Mixed-base error detected.")


if __name__ == "__main__":
    shifts()
    lower_copies()
