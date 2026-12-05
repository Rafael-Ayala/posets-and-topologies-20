#!/usr/bin/env python3
"""Cross-check the P(20) 15-point rows against the published P(19) table.

Run with the two gzip tables as positional arguments, P(19) first. The first
table is pinned to commit 704b5eab45ded166ed8fbfa4ed3de81b5eed5ee5 of
Rafael-Ayala/posets-and-topologies-19. The P(20) verifier separately checks
coverage of all other strata. All arithmetic here uses Python integers.
"""
import argparse
import csv
import gzip
import hashlib
import math
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path

PRIMES = (2305843009213693951, 2305843009213693921,
          2305843009213693907, 2305843009213693723)
P19_SHA256 = '97884428707976ad02dd3d5c4b4177b2e7cfe050f5a081f085464f555c941527'
G16 = (83480529785490157813844256579, 28441643117705315333254490986318,
       11344858065618251316427764256980898, 5322963351172775869497071016032650486,
       2954997625790351969485154266039478036626)
PARTS = 307200
PARENTS = 68275077901156
PRODUCT = math.prod(PRIMES[:3])
FACTORS = tuple(PRODUCT // p * pow(PRODUCT // p, -1, p) for p in PRIMES[:3])
MIN_PAIR = min(p*q for j, p in enumerate(PRIMES) for q in PRIMES[j+1:])
OLD_HEADER = ['shard', 'parents', 'children', 'maxd'] + [
    'm{}_p{}'.format(k, j) for k in range(5) for j in range(4)]
NEW_HEADER = ['i', 'parts', 'parents', 'm', 'r'] + [
    '{}p{}'.format(label, j) for label in ('', 'weight_', 'diag_') for j in range(4)]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def integer(residues, label):
    require(len(residues) == 4 and all(0 <= r < p for r, p in zip(residues, PRIMES)),
            label + ' malformed residue vector')
    x = sum(r*t for r, t in zip(residues[:3], FACTORS)) % PRODUCT
    require(x % PRIMES[3] == residues[3], label + ' fourth-prime mismatch')
    return x


def run(old_table, new_table):
    require(sha256(old_table) == P19_SHA256, 'P(19) data hash differs from the published table')
    G_totals = [0] * 5
    pair_counts = [0, 0, 0]
    nrows = parents = 0
    with ExitStack() as files:
        old = csv.reader(files.enter_context(gzip.open(old_table, 'rt', encoding='ascii', newline='')))
        new = csv.reader(files.enter_context(gzip.open(new_table, 'rt', encoding='ascii', newline='')))
        require(next(old) == OLD_HEADER and next(new) == NEW_HEADER, 'table header mismatch')
        for i, (a, b) in enumerate(zip_longest(old, (row for row in new if row[3] == '15'))):
            label = '15-point shard {}'.format(i)
            require(a is not None and len(a) == len(OLD_HEADER) and b is not None
                    and len(b) == len(NEW_HEADER), label + ' missing or malformed')
            oldrow, newrow = list(map(int, a)), list(map(int, b))
            index, count, children, maxd = oldrow[:4]
            require(index == i and newrow[:5] == [i, PARTS, count, 15, 2], label + ' identity or parent count')
            parents += count
            nrows += 1
            moments = [integer(oldrow[4+4*k:8+4*k], label + ' P(19) k={}'.format(k)) for k in range(5)]
            for k, value in enumerate(moments):
                require(value <= G16[k] < PRODUCT, label + ' P(19) moment bound')
                G_totals[k] += value
            H, W, D = [integer(newrow[s:s+4], label + ' P(20)') for s in (5, 9, 13)]
            require(0 <= children and 0 <= maxd <= (1 << 15) and
                    ((count == children == maxd == 0) or (count > 0 and maxd >= 16)),
                    label + ' invalid historical diagnostics')
            # P(19) computed each C_k = sum_Q w(Q) sum_insertions d(child)^k.
            # P(20) computed D = sum_Q w(Q) d(Q)^5 and H = sum_Q w(Q) H_2(Q).
            # At least 2*d-1 distinct insertions make the new label minimal or
            # maximal, with only the isolated insertion counted both ways.
            # Each child has at least d+1 ideals. Thus for k>=1 the contribution
            # per parent is at least (2*d-1)*(d+1)^k >= 2*d^(k+1).
            # Each child has at most 2*d ideals by restricting to the old labels.
            require(moments[0] >= max(children, 31*W) and moments[0] <= min(children*math.factorial(15), W*maxd**2),
                    label + ' one-point insertion count bound')
            for k in range(1, 5):
                require(2*D <= maxd**(4-k)*moments[k], label + ' P(19) insertion vs P(20) diagonal')
                require(moments[k] <= (2*maxd)**k*moments[0], label + ' historical child-ideal bound')
            require(W*16**5 <= D <= W*maxd**5, label + ' P(19) maxd vs P(20) labeled diagonal')
            # There are d^2 ordered attachments of two specified minima; each
            # extension has at most 4*d ideals. It follows H <= 64*D <= 32*C_4.
            # The following bounds only use old published diagnostics/moments.
            wb = count*math.factorial(15)
            db = min(wb*maxd**5, min(maxd**(4-k)*moments[k]//2 for k in range(1,5)))
            # For an ordered pair of filters A,B let a,b be the numbers of old
            # ideals that avoid A,B. The doubly marked extension has
            # v=d+a+b+c ideals, where c counts ideals avoiding A union B.
            # Thus c<=min(a,b). With t=(a+b)/(2*d) in [0,1],
            # (1+3*t)^3 <= 4*(1+t)^4 (the ratio increases on [0,1]).
            # Convexity of the fourth power gives
            # d*v^3 <= 2*((d+a)^4+(d+b)^4). Each of the d possible filters
            # occurs d times in each coordinate of the ordered pairs. Summing
            # yields H_2(Q)<=4*sum_A (d+a)^4. Those one-minimum insertions
            # are a subset of the one-point insertions counted in C_4.
            hb = min(64*db, 4*moments[4])
            for j, (value, bound) in enumerate(((H,hb),(W,wb),(D,db))):
                require(value <= bound, label + ' historical upper bound')
                pair_counts[j] += bound < MIN_PAIR
    require(nrows == PARTS and parents == PARENTS and tuple(G_totals) == G16,
            'historical parent coverage or reconstructed moments differ')
    require(pair_counts == [PARTS]*3, 'historical two-prime uniqueness bounds failed')
    print('P(19) compressed SHA-256', P19_SHA256)
    print('P(20) compressed SHA-256', sha256(new_table))
    print('Matched 15-point shard IDs and parent counts', nrows)
    print('Total 15-point parents', parents)
    print('Reconstructed published G(16,0..4)', *G_totals)
    print('P(19) max-ideal and one-point insertion bounds passed for all', nrows, 'P(20) 15-point rows')
    print('Independent P(19)-based upper bounds below every two-prime product')
    for name, count in zip(('marked', 'weight', 'diagonal'), pair_counts):
        print(name, count, 'of', nrows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('p19_table', type=Path)
    parser.add_argument('p20_table', type=Path)
    args = parser.parse_args()
    run(args.p19_table, args.p20_table)
