#!/usr/bin/env python3
"""Finite exact checks for grid-dimension.tex."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product


@lru_cache(None)
def partitions(t):
    """Every partition into minimal zero subsums, omitting zero entries."""
    assert sum(t) == 0
    support = tuple(i for i, v in enumerate(t) if v)
    if not support:
        return ((),)
    results = []
    blocks = []
    for count in range(1, len(support)):
        for other in combinations(support[1:], count):
            block = frozenset((support[0], *other))
            if sum(t[i] for i in block) or any(b < block for b in blocks):
                continue
            blocks.append(block)
            rest = tuple(0 if i in block else v for i, v in enumerate(t))
            results += [(block, *tail) for tail in partitions(rest)]
    assert results
    return tuple(results)


def projective_graph():
    checks = tuples = 0
    for n in range(3, 8):
        for t in combinations_with_replacement((-3, -2, -1, 1, 2, 3), n):
            if sum(t) != 0 or len(partitions(t)[0]) != 1:
                continue
            tuples += 1
            for d in product((-1, 0, 1), repeat=n):
                if len(set(d)) == 1 or sum(v*x for v, x in zip(d, t)) != 0:
                    continue
                def blocks(a):
                    return partitions(tuple((v-a)*x for v, x in zip(d, t)))
                for a, b in combinations(sorted(set(d)), 2):
                    for first, second in product(blocks(a), blocks(b)):
                        seen = {0}
                        for _ in range(n):
                            for part in first + second:
                                if seen & part:
                                    seen |= part
                        assert len(seen) == n
                        checks += 1
    print("Minimal sorted tuples and connectivity checks", tuples, checks)
    assert checks > 0


def determinant(x, y):
    return x[0]*y[1] - y[0]*x[1]


def minus(x, y):
    return x[0]-y[0], x[1]-y[1]


def affine_basis(points):
    u = points[0]
    v = next((z for z in points if z != u), None)
    if v is None:
        return (u,)
    t = next((z for z in points if determinant(minus(z, u), minus(v, u))), None)
    return (u, v) if t is None else (u, v, t)


def skew():
    M = 11
    counts = [0]*3
    checks = 0
    for r, s in ((0, 0), (70, 53)):
        P, Q = 2**r, 3**s
        targets = {}
        for i, j, k in product(range(6), repeat=3):
            x, y, z = P*2**i, Q*3**j, P*2**k
            targets[x-z, y] = ((x,x), (-z,-z), (0, y))
        for u, v in (((P, 0), (0, Q)), ((P, Q), (-P, 2*Q)),
                     ((2**130, 0), (0, Q)), ((2**130, 0), (0, 3**130))):
            def transform(h):
                return (h[0]*u[0]+h[1]*v[0], Q+h[0]*u[1]+h[1]*v[1])
            points = [z for z in product(range(M), repeat=2) if transform(z) in targets]
            basis = affine_basis(points)
            counts[len(basis)-1] += len(points)
            for z in points:
                # Test skew target (x-z,y+x-z) and the corresponding
                # affine map. Encode pairs into one integer with
                # enough separation for all subsums in this identity.
                terms = targets[transform(z)]
                if sum(t[0] for t in terms) == 0:
                    terms = terms[-1:]
                affine = [(0, -Q), (-u[0]*z[0], -sum(u)*z[0]),
                          (-v[0]*z[1], -sum(v)*z[1])]
                terms_all = terms + tuple(affine)
                step = 1 + sum(abs(x) for x, _ in terms_all)
                packed = tuple(x + step*y for x, y in terms_all)
                for blocks in partitions(packed):
                    for part in blocks:
                        if min(part) < len(terms):
                            assert max(part) >= len(terms)
                        assert all(sum(terms_all[i][j] for i in part) == 0
                                   for j in range(2))
                        checks += 1
    print("Successful points by affine rank and block checks", counts, checks)
    assert all(counts)


def perturb():
    count = 0
    for a, b in ((2, 3), (3, 2), (4, 6), (15, 10)):
        for ell in range(1, 17):
            A0 = b**ell
            if A0 < 200:
                continue
            C = 10**8
            t = F(1, 10**8*b*A0)
            eps = t/(10**5*C*(1+max(a,b)))
            B = b**8
            G = B**4*A0
            F0 = B**4*G
            for da, df, dp, dv, dl in product((-eps/4, eps/4), repeat=5):
                A, X = A0+da, F0+df
                P, V = A0-t+dp, F0+G+1+dv
                M = V-X
                assert P <= A < a*P and X < V <= a*X and G <= M < b*G
                T, R = A-P, M-G
                W = T/C
                assert R >= 10**9*b*T and A >= 100*R
                assert abs(A-A0) <= W and abs(A0+dl-A) <= W
                assert B*A/(2*b) < F(B*A0, b) < B*A
                assert B*A < G < X/B
                assert T <= 3*t/2+dl <= 2*T
                assert A <= A0*(1+3*t/2)+dl <= A+R/10**5
                assert A*T <= 7*R*R/10**5
                count += 1
    print("Perturbations of normalized parameters", count)


def phase_boxes():
    # Find one common rectangle for all phases of each interval.
    # Keep a rigorous enclosure down to zero for both power tails.
    # Avoid x=P-Q and x+y=P+Q, with P=2^h and Q=z 3^j.
    first = [(F(1, 2**i),)*2 for i in range(8)] + [(F(0), F(1, 256))]
    certificates = 0
    for i in range(32, 96):
        lo, hi = F(i, 96), F(i+1, 96)
        second = [(lo/3**j, hi/3**j) for j in range(6)] + [(F(0), hi/729)]
        diff = [(p-t, q-s) for (p, q), (s, t) in product(first, second)]
        add = [(p+s, q+t) for (p, q), (s, t) in product(first, second)]
        def clear(u, v, boxes):
            return all(b < u or v < a for a, b in boxes)
        mesh = [(F(j, 128), F(j+1, 128)) for j in range(33, 95)]
        assert any(clear(x, u, diff) and clear(x+y, u+v, add)
                   for (x, u), (y, v) in product(mesh, repeat=2))
        certificates += 1
    print("Rational phase intervals with whole boxes", certificates)


if __name__ == "__main__":
    projective_graph()
    skew()
    phase_boxes()
    perturb()
