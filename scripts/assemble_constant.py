#!/usr/bin/env python3
"""Rebuild the fixed P(20) assembly inputs from the published P(19) data."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import re
import runpy


HERE = Path(__file__).resolve().parent
# Rafael-Ayala/posets-and-topologies-19 at 704b5eab45ded166ed8fbfa4ed3de81b5eed5ee5
DATA_HASHES = {
    'd_histograms.txt': 'f27de5b782a2dd9a2c230359f38f52d1e32712768962b8936edeb2f6179503f6',
    'moments.csv': 'eb139efdea5427089520dec628947794f3e8516f4ac564aefeb3c43d8aacc759',
}
PUBLISHED_T19 = 689054943207246404281592791142107048261


def choose(n, k):
    return math.factorial(n) // (math.factorial(k) * math.factorial(n - k))


def topology_coefficients(n):
    """Stirling numbers of the second kind S(n,k), for k=0,...,n."""
    row = [1]
    for _ in range(n):
        row = [k * a + b for k, (a, b) in enumerate(zip(row + [0], [0] + row))]
    return row


def check_anchors(assembler, reference):
    for filename, expected in DATA_HASHES.items():
        if hashlib.sha256((reference / filename).read_bytes()).hexdigest() != expected:
            raise ValueError('source digest mismatch for ' + filename)

    # H_m gives order-ideal counts d and their multiplicities among labeled posets.
    hist = {0: [(1, 1)]}
    with (reference / 'd_histograms.txt').open() as stream:
        for line in stream:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            header = re.fullmatch(r'd-histogram for n=(\d+):', line)
            if header:
                m = int(header.group(1))
                hist[m] = []
            else:
                row = re.fullmatch(r'd=(\d+): (\d+)', line)
                if row is None:
                    raise ValueError('unrecognized histogram row: ' + line)
                hist[m].append(tuple(map(int, row.groups())))

    with (reference / 'moments.csv').open(newline='') as stream:
        moments = {int(row['m']): tuple(int(row['G_m_' + str(k)]) for k in range(5))
                   for row in csv.DictReader(stream)}

    def moment(m, k):
        if m == 16:
            return moments[16][k]
        return sum(multiplicity * d ** k for d, multiplicity in hist[m])

    for m in range(16):
        if tuple(moment(m, k) for k in range(5)) != moments[m]:
            raise ValueError('published moments disagree with the histogram at m=' + str(m))

    # Erne-Stege's order-three reduction; G(16,k) comes from the P(19) harvest.
    def coefficient(n, m):
        return (-1) ** (n - m + 1) * choose(n - 1 - m, 2) * choose(n, m)

    labeled = [moments[m][0] for m in range(17)]
    for n in range(17, 20):
        lower = sum(coefficient(n, m) * moment(m, n - m) for m in range(n - 2))
        labeled.append(choose(n + 1, 2) * labeled[-1] + lower)

    diagonal = tuple(moment(m, 20 - m) for m in range(16))
    intercept = (choose(21, 2) * labeled[19]
                 + sum(coefficient(20, m) * moment(m, 20 - m) for m in range(17)))
    frozen = runpy.run_path(str(assembler))
    for name, calculated in [('LABELED', tuple(labeled)), ('G16', moments[16]),
                             ('DIAGONAL', diagonal), ('AFFINE', intercept)]:
        if calculated != frozen[name]:
            raise ValueError('production anchor mismatch for ' + name)
    slope = coefficient(20, 17)
    if slope != 1140:
        raise ValueError('unexpected frontier coefficient')
    t19 = sum(s * p for s, p in zip(topology_coefficients(19), labeled))
    if t19 != PUBLISHED_T19:
        raise ValueError('Stirling transform disagrees with published T(19)')
    stirling20 = topology_coefficients(20)
    offset = sum(stirling20[k] * labeled[k] for k in range(20))
    print('Verified all 16 lower diagonal moments, G(16,0..4), and P(0..19).')
    print('P(20) = {} * G(17,3) {:+d}'.format(slope, intercept))
    print('T(19) = {}'.format(t19))
    print('T(20) = P(20) + {}'.format(offset))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--assembler', type=Path, default=HERE / 'assemble.py')
    parser.add_argument('--reference', type=Path, default=HERE.parent / 'data')
    args = parser.parse_args()
    try:
        check_anchors(args.assembler, args.reference)
    except (OSError, ValueError) as error:
        parser.exit(1, str(error) + '\n')
