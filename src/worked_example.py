#!/usr/bin/env python3
"""The one-point core and the two marked minima of the worked example.

Use literal relations on the fixed labels x, y, c. For three points there are
only 27 choices of pairwise comparisons, so every ideal can be listed.
"""
from itertools import combinations, product

LABELS = ('x', 'y', 'c')


def orders():
    pairs = tuple(combinations(LABELS, 2))
    for comparisons in product((-1, 0, 1), repeat=len(pairs)):
        below = set()
        for (a, b), choice in zip(pairs, comparisons):
            if choice == 1:
                below.add((a, b))
            elif choice == -1:
                below.add((b, a))
        if all((a, d) in below for a, b in below for c, d in below if b == c):
            yield below


def ideal_count(below):
    count = 0
    for size in range(len(LABELS) + 1):
        for subset in combinations(LABELS, size):
            if all(b not in subset or a in subset for a, b in below):
                count += 1
    return count


def main():
    print('Core {c}, with x and y specified to be minimal')
    print('Points below c     Ideals   Ordered triples')
    pair_total = 0
    for attached in ((), ('x',), ('y',), ('x', 'y')):
        below = {(a, 'c') for a in attached}
        d = ideal_count(below)
        pair_total += d**3
        names = '{' + ','.join(attached) + '}'
        print(f'{names:<17} {d:>7} {d**3:>17}')
    print(f'Contribution of a specified pair = {pair_total}')

    # Among the three pairs of labels the same four attachments occur.
    # The three-point antichain has all pairs minimal and is counted three
    # times in their sum. Subtract two copies, then add the unique-minimum cases.
    unique = antichain = total = number = 0
    for below in orders():
        minima = set(LABELS) - {upper for _, upper in below}
        triples = ideal_count(below)**3
        if len(minima) == 1:
            unique += triples
        if len(minima) == 3:
            antichain += triples
        total += triples
        number += 1

    recovered = unique + 3*pair_total - 2*antichain
    if (number, total, recovered, pair_total) != (19, 2942, 2942, 1069):
        raise ValueError('The enumeration fails to reproduce the worked example.')
    print(f'G(3,3) from marking minima = {unique} + 3*{pair_total} - 2*{antichain} = {recovered}')
    print(f'G(3,3) by direct enumeration of all {number} labeled orders = {total}')


if __name__ == '__main__':
    main()
