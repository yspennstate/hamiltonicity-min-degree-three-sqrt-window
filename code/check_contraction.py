"""Exhaust the labelled degree classes in three small contraction experiments."""
from collections import Counter
from itertools import combinations
from math import comb, factorial
from fractions import Fraction


def graphs_with_degrees(degrees):
    """Choose forward neighbours of the least unprocessed vertex."""
    def extend(v, remaining, edges):
        if v == len(degrees):
            yield frozenset(edges)
            return
        available = [w for w in range(v+1, len(degrees)) if remaining[w]]
        for neighbours in combinations(available, remaining[v]):
            rest = remaining.copy()
            rest[v] = 0
            for w in neighbours:
                rest[w] -= 1
            if any(rest[w] > len(degrees)-v-2 for w in range(v+1, len(degrees))):
                continue
            yield from extend(v+1, rest, edges + [(v, w) for w in neighbours])
    yield from extend(0, list(degrees), [])


def check_graphs():
    cases = [
        ('one edge', ((0, 7),), [0, 1, 2, 3, 4, 5, 6, 0], [4]+[3]*6, 6),
        ('two edges', ((0, 6), (1, 7)), [0, 1, 2, 3, 4, 5, 0, 1], [4, 4]+[3]*4, 36),
        ('two-edge path', ((0, 6), (6, 7)), [0, 1, 2, 3, 4, 5, 0, 0], [5]+[3]*5, 30),
    ]
    images = [Counter() for _ in cases]
    total = 0
    for edges in graphs_with_degrees([3]*8):
        total += 1
        for counts, (_, roots, labels, _, _) in zip(images, cases):
            if not all(e in edges for e in roots):
                continue
            projected = [tuple(sorted((labels[v],labels[w]))) for v,w in edges.difference(roots)]
            if any(v == w for v,w in projected) or len(set(projected)) != len(projected):
                continue
            counts[frozenset(projected)] += 1
    assert total == 19355
    print('Labelled cubic graphs on eight vertices:', total)
    for counts, (name, _, _, degrees, expected) in zip(images, cases):
        target = set(graphs_with_degrees(degrees))
        assert target == set(counts)
        assert set(counts.values()) == {expected}
        print(f'{name}: {len(target)} distinct labelled quotients, {expected} preimages each')


def check_root_profiles():
    # Independent finite counting of samples of half-edges.
    for n in (4, 6):
        for s in range(5):
            observed = Counter()
            for sample in combinations(range(3*n), 2*s):
                loads = Counter(x//3 for x in sample)
                if max(loads.values(), default=0) <= 2:
                    observed[sum(x == 2 for x in loads.values())] += 1
            for k in range(s+1):
                singles = 2*s-2*k
                predicted = comb(n,k)*comb(n-k,singles)*3**(singles+k)
                assert observed[k] == predicted
    print('Root occupancy formula agrees with direct subset enumeration for N=4,6 and s=0,...,4.')


def check_target_tail():
    # Enumerate allocations independently, without using a partition-function recurrence.
    def allocations(n, s):
        if n == 1:
            yield (s,)
        else:
            for x in range(s+1):
                for tail in allocations(n-1,s-x):
                    yield (x,)+tail
    checked = 0
    for n in (4, 6, 8, 10):
        for s in range(min(6,n)):
            total = Fraction(0)
            tails = [Fraction(0) for _ in range(4)]
            for x in allocations(n,s):
                weight = Fraction(1)
                for y in x:
                    weight *= Fraction(6,factorial(3+y))
                total += weight
                for h in (1,2,3):
                    if x[0] >= h:
                        tails[h] += weight
            for h in (1,2,3):
                assert tails[h]/total <= Fraction(s,n-s+1)**h
                checked += 1
    print(f'Target degree tail bound holds in all {checked} rational comparisons.')


if __name__ == '__main__':
    check_graphs()
    check_root_profiles()
    check_target_tail()
