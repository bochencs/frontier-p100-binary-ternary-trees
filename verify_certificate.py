"""Exact orbit, cone and convolution checks. Run with ordinary Python 3.9+."""

import itertools
import json
import math
from pathlib import Path

if not __debug__:
    raise SystemExit("Refusing optimized Python: assertions must be enabled")

SEEDS = [
    [1] * 3 + [0] * 6,
    [-8] + [7] * 8,
    [6, -3, -3] + [14] * 6,
    [-6, 3, 3] + [14] * 6,
    [54, -21, -21] + [49] * 6,
    [133, 133, -242] + [343] * 6,
    [122, -28, -28] + [77] * 3 + [152] * 3,
    [1435, 245, 245] * 2 + [1696, 1736, 1736],
    [-609, 1266, -609] + [2401] * 6,
    [294, 294, -456] + [539] * 3 + [1064] * 3,
    [5243, 343, 343] * 2 + [7718, 7693, 7693],
    [2588, -1162, -1162] + [3773] * 3 + [7448] * 3,
]


def permutations():
    for aa, bb, cc, dd, shift, offset in itertools.product(range(3), repeat=6):
        if (aa * dd - bb * cc) % 3 == 1:
            yield tuple(3 * ((aa * row + bb * col + shift) % 3)
                        + (cc * row + dd * col + offset) % 3
                        for row, col in itertools.product(range(3), repeat=2))


GROUP = list(permutations())
RAYS = sorted({tuple(seed[index] for index in perm) for seed in SEEDS for perm in GROUP})


def multiply(left, right):
    result = []
    for start in (0, 3, 6):
        low, mid, high = left[start:start + 3]
        first, second, third = right[start:start + 3]
        result.extend((low*first + mid*third + high*second,
                       low*second + mid*first + high*third,
                       low*third + mid*second + high*first))
    return tuple(result)


def targets():
    products = set()
    for left, right in itertools.combinations_with_replacement(RAYS, 2):
        row = multiply(left, right)
        if any(row):
            assert sum(row) > 0
            products.add(row)
    while products:
        sample = products.pop()
        orbit = {tuple(sample[index] for index in perm) for perm in GROUP}
        products.difference_update(orbit)
        yield min(orbit)


def add(one, two):
    return 3 * ((one//3 + two//3) % 3) + (one%3 + two%3) % 3


def neg(one):
    return 3 * ((-(one//3)) % 3) + (-one) % 3


def triples():
    states = [{tuple(seed[idx] for idx in perm) for perm in GROUP} for seed in SEEDS[1:]]
    for first, seed in enumerate(SEEDS[1:]):
        left = tuple(seed)
        stabilizer = [perm for perm in GROUP if tuple(left[idx] for idx in perm) == left]
        for second in range(first, len(states)):
            remaining = states[second].copy()
            while remaining:
                right = min(remaining)
                remaining.difference_update(
                    tuple(right[perm[add(idx, delta)]] for idx in range(9))
                    for perm in stabilizer for delta in range(9))
                for third in range(second, len(states)):
                    for last in states[third]:
                        yield left, right, last


def ternary_targets():
    table = [[(point, add(point, neg(out)), neg(add(point, out)))
              for point in range(9)] for out in range(9)]
    lines = [[tuple(pos for pos in range(9) if (aa*(pos//3)+bb*(pos%3)) % 3 == offset)
              for offset in range(3)] for aa, bb in [(1, 0), (0, 1), (1, 1), (1, 2)]]
    unique = set()
    count = 0
    for left, right, last in triples():
        count += 1
        row = tuple(sum(left[one]*right[two]*last[three] for one, two, three in part)
                    for part in table)
        if not any(row):
            continue
        assert sum(row) > 0
        minima = [min(sum(row[index] for index in line) for line in group) for group in lines]
        if min(minima) < 0 or sum(minima) < sum(row):
            unique.add(row)
    print(f'{count} ternary representatives tested before output reduction')
    while unique:
        row = unique.pop()
        orbit = {tuple(row[idx] for idx in perm) for perm in GROUP}
        unique.difference_update(orbit)
        yield min(orbit)


def identities(rows, name):
    data = json.loads(Path(__file__).with_name(name).read_text())
    assert len(rows) == len(data)
    for row, (scale, terms) in zip(rows, data):
        assert type(scale) is int and scale > 0
        total = [0] * 9
        for index, factor in terms:
            assert type(index) is int and 0 <= index < len(RAYS)
            assert type(factor) is int and factor > 0
            for pos, value in enumerate(RAYS[index]):
                total[pos] += factor * value
        assert total == [scale * value for value in row]


def verify():
    assert len(set(GROUP)) == 216
    assert SEEDS[0] == [1, 1, 1, 0, 0, 0, 0, 0, 0]
    assert SEEDS[1] == [-8] + [7] * 8
    assert all(sum(ray) > 0 and 6 * min(ray) >= -sum(ray) for ray in RAYS)
    ray_set = set(RAYS)
    assert all(tuple(ray[3*(idx//3)+(-idx)%3] for idx in range(9)) in ray_set for ray in RAYS)
    rows = sorted(targets())
    identities(rows, 'cone.json')
    print(f'{len(SEEDS)} seeds; {len(RAYS)} rays; {math.comb(len(RAYS)+1, 2)} unordered pairs')
    print(f'{len(rows)} binary product orbits verified by integer identities')
    extra = sorted(ternary_targets())
    identities(extra, 'ternary.json')
    print(f'{len(extra)} additional ternary orbits verified by integer identities')
    print('PASS: minimum normalized Wigner entry >= -1/6; Strange fidelity <= 3/4')


if __name__ == '__main__':
    verify()
