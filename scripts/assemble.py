#!/usr/bin/env python3
"""Validate marked-minimum census shards and assemble P(20). Python 3.6+."""
import argparse
import csv
import math
import os
import re
import sys
from pathlib import Path

PRIMES = (2305843009213693951, 2305843009213693921,
          2305843009213693907, 2305843009213693723)
UNLABELED = (1, 1, 2, 5, 16, 63, 318, 2045, 16999, 183231, 2567284,
             46749427, 1104891746, 33823827452, 1338193159771, 68275077901156)
LABELED = (1, 1, 3, 19, 219, 4231, 130023, 6129859, 431723379, 44511042511,
           6611065248783, 1396281677105899, 414864951055853499,
           171850728381587059351, 98484324257128207032183, 77567171020440688353049939,
           83480529785490157813844256579, 122152541250295322862941281269151,
           241939392597201176602897820148085023, 646099441937791106493755218560442089979)
G16 = (LABELED[16], 28441643117705315333254490986318, 11344858065618251316427764256980898,
       5322963351172775869497071016032650486, 2954997625790351969485154266039478036626)
# Sum of C(d)*d**(20-m) in posets-and-topologies-19/data/d_histograms.txt
# SHA256 f27de5b782a2dd9a2c230359f38f52d1e32712768962b8936edeb2f6179503f6.
DIAGONAL = (1, 524288, 69494317714, 2358040486287518, 20957826183425938786,
            50889684102725433736358, 36439420543224580922521234,
            8770406046998955617108147558, 860290809866387706941253691666,
            42719140637254232853453869292998, 1286302082334271237221971618386354,
            26594201923615043575367043080024198, 409710794499865245448522252669743346,
            4969318302831292386496143274566134438, 49311354272058885133715081077027041874,
            411730626836092088499148118564128132838)
# Independent triple loops over core ideals, without the census lattice kernels.
SMALL_MARKED = (2251799813685248, 19033249870583512705, 42436965177483407105773,
                26329382369514590314870735, 5023793240278212166278133837,
                349881552566829905098264348135, 11265770127058639411756530280213)
AFFINE = -18816143183492388184833225289524409194910701
NAMES = ['parents', 'm', 'r'] + [prefix + 'p' + str(i)
         for prefix in ('', 'weight_', 'diag_') for i in range(4)]
PATTERN = re.compile(r'shard-(\d+)-(\d+)-of-(\d+)\.csv')
MODULUS = PRIMES[0] * PRIMES[1] * PRIMES[2]
# Fermat inversion works in Python 3.6 (negative modular powers require 3.8).
CRT_FACTORS = tuple((MODULUS//p) * pow(MODULUS//p, p-2, p) for p in PRIMES[:3])


def choose(n, k):
    return math.factorial(n) // (math.factorial(k) * math.factorial(n-k))


def checked_value(values, lower, upper, label):
    if not 0 <= lower <= upper < MODULUS:
        raise ValueError('{} invalid uniqueness bound'.format(label))
    if any(not 0 <= residue < p for residue, p in zip(values, PRIMES)):
        raise ValueError('{} residue out of range'.format(label))
    result = sum(value*factor for value, factor in zip(values, CRT_FACTORS)) % MODULUS
    if result % PRIMES[3] != values[3]:
        raise ValueError('{} fourth-prime check failed'.format(label))
    if not lower <= result <= upper:
        raise ValueError('{} outside bounds'.format(label))
    return result


def verify_row(path):
    name = PATTERN.fullmatch(path.name)
    if not name:
        raise ValueError('unexpected shard filename {}'.format(path))
    m, index, parts = map(int, name.groups())
    if not (0 <= m <= 15 and 0 <= index < parts and (m or parts == 1)):
        raise ValueError('invalid shard parameters {}'.format(path))
    try:
        with path.open(newline='') as stream:
            rows = list(csv.reader(stream))
        if len(rows) != 2 or rows[0] != NAMES or len(rows[1]) != len(NAMES):
            raise ValueError('expected exact worker header and one CSV row')
        vals = [int(v) for v in rows[1]]
        parents, reported_m, r = vals[:3]
        if (reported_m, r) != (m, 17-m) or not 0 <= parents <= UNLABELED[m]:
            raise ValueError('m, r or parent count disagrees with filename or census')
        weight = checked_value(vals[7:11], parents, min(LABELED[m], parents*math.factorial(m)), 'weight')
        # A linear extension of Q gives at least m+1 distinct prefix ideals.
        diagonal = checked_value(vals[11:15], weight*(m+1)**(20-m),
                                 min(DIAGONAL[m], weight << (m*(20-m))), 'diagonal')
        # For each core, the extension with the r new minima all isolated has
        # 2**r*d ideals. Upper bound: <=2**(m*r) extensions, <=2**17 ideals.
        marked = checked_value(vals[3:7], weight*((m+1) << r)**3,
                               min(LABELED[17] << 51, weight << (m*r+51)), 'marked')
    except (ValueError, csv.Error) as exc:
        raise ValueError('{}: {}'.format(path, exc))
    return m, index, parts, parents, weight, diagonal, marked


class Stratum:
    def __init__(self, parts):
        self.parts = parts
        self.indices = set()
        self.parents = self.weight = self.diagonal = self.marked = 0

    def add(self, path, row):
        m, index, parts, parents, weight, diagonal, marked = row
        if parts != self.parts or index in self.indices:
            raise ValueError('{}: repeated index or inconsistent partition'.format(path))
        self.indices.add(index)
        self.parents += parents
        self.weight += weight
        self.diagonal += diagonal
        self.marked += marked
        if self.parents > UNLABELED[m] or self.weight > LABELED[m] or self.diagonal > DIAGONAL[m]:
            raise ValueError('{}: partial totals exceed known full census'.format(path))

    def check_complete(self, m):
        if len(self.indices) != self.parts:
            return False
        if (self.parents, self.weight, self.diagonal) != (UNLABELED[m], LABELED[m], DIAGONAL[m]):
            raise ValueError('m={}: complete class count, labeled weight or published diagonal mismatch'.format(m))
        if m < len(SMALL_MARKED) and self.marked != SMALL_MARKED[m]:
            raise ValueError('m={}: independently enumerated marked subtotal disagrees'.format(m))
        if self.marked > LABELED[17] << 51:
            raise ValueError('m={}: marked subtotal exceeds full 17-point moment bound'.format(m))
        return True


def assembly(n, previous, banked, marked, diagonal):
    f = n-3
    unique = f * sum(choose(3,k)*banked[k] for k in range(4))
    frontier = unique + sum((-1)**r * (r-1) * choose(f,r) * marked[r] for r in range(2,f+1))
    terms = dict(diagonal)
    terms[f-1], terms[f] = banked[4], frontier
    count = choose(n+1,2)*previous - sum((-1)**(n-m)*choose(n-1-m,2)*choose(n,m)*terms[m]
                                          for m in range(n-2))
    return frontier, count


def iter_shards(directory):
    """Visit each result once without retaining every path as pathlib 3.6 does."""
    def raise_error(error):
        raise error

    for parent, _, files in os.walk(str(directory), onerror=raise_error, followlinks=False):
        for name in files:
            if name.startswith('shard-') and name.endswith('.csv'):
                yield Path(parent) / name


def read_parent_reference(path):
    if path is None:
        return None
    counts = []
    with path.open() as stream:
        for i, line in enumerate(stream):
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 2 or int(fields[0]) != i or int(fields[1]) < 0:
                raise ValueError('{}: invalid archival parent-count row {}'.format(path, i))
            counts.append(int(fields[1]))
    if len(counts) != 307200 or sum(counts) != UNLABELED[15]:
        raise ValueError('{}: archival reference coverage or total mismatch'.format(path))
    return counts


def check_reference(path, row, counts):
    m, index, parts, parents = row[:4]
    if counts is not None and m == 15:
        if parts != len(counts) or parents != counts[index]:
            raise ValueError('{}: shard count differs from the archival m=15 partition'.format(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--check-complete', action='store_true', help='validate finished strata and show partial coverage')
    mode.add_argument('--verify-row', action='store_true', help='validate one named shard file')
    parser.add_argument('--parent-reference', type=Path, help='optional m=15 archival shard-index/count TSV (307200 parts)')
    parser.add_argument('path', type=Path)
    args = parser.parse_args()
    counts = read_parent_reference(args.parent_reference)
    if args.verify_row:
        row = verify_row(args.path)
        check_reference(args.path,row,counts)
        m, index, parts = row[:3]
        if parts == 1:
            group = Stratum(parts)
            group.add(args.path, row)
            group.check_complete(m)
        print('verified m={} shard {}/{} parents={}'.format(m, index, parts, row[3]))
        return
    if not args.path.is_dir():
        raise ValueError('missing directory {}'.format(args.path))
    strata = {}
    for path in iter_shards(args.path):
        row = verify_row(path)
        check_reference(path,row,counts)
        m, index, parts = row[:3]
        if m not in strata:
            strata[m] = Stratum(parts)
        strata[m].add(path,row)
    complete = []
    for m in range(16):
        group = strata.get(m)
        if group is None:
            print('m={} no rows'.format(m))
        elif group.check_complete(m):
            complete.append(m)
            print('m={} checked all {} shards, {} classes'.format(m,group.parts,group.parents))
        else:
            print('m={} {}/{} shards, {} classes'.format(m,len(group.indices),group.parts,group.parents))
    if args.check_complete:
        return
    if len(complete) != 16:
        raise ValueError('final assembly requires all 16 verified strata')
    marked = {17-m:g.marked for m,g in strata.items()}
    frontier, count = assembly(20, LABELED[19], G16, marked, {m:g.diagonal for m,g in strata.items()})
    if count - 1140*frontier != AFFINE:
        raise ValueError('Erne-Stege assembly disagrees with independent affine constant')
    if frontier % 8821612800 != 2287685078:
        raise ValueError('G(17,3) disagrees with Tuffal Table 5')
    if count % 117327450240000 != 68328543870219:
        raise ValueError('P(20) disagrees with the combined congruence')
    if count < 1726701604209195886970206125534963379281687 or count**9 > LABELED[19]**10:
        raise ValueError('P(20) outside the proved interval')
    print('G(17,3) = {}\nP(20) = {}'.format(frontier,count))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))
