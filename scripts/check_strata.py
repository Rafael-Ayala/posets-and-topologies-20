#!/usr/bin/env python3
"""Predict row totals from independently generated small posets and fixed-point congruences."""
import argparse
import csv
import gzip
import math
from collections import Counter
from pathlib import Path

from replay_small import PRIMES, enumerate_ideals, fixtures

SMALL = 8
CYCLES = (2, 3, 5, 7, 11, 13, 17, 19)
FIELDS = ('marked', 'weight', 'diagonal')
PARTS = (1,)*10 + (8, 64, 512, 32768, 131072, 307200)
P17 = 122152541250295322862941281269151


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def trace_histogram(ideals, m):
    """Distribution of the number of choices for one marked minimum, over ideal triples."""
    d = len(ideals)
    supersets = [0] * (1 << m)
    for mask in ideals:
        supersets[mask] = sum(other & mask == mask for other in ideals)
    histogram = [0] * (8*d + 1)
    for i, a in enumerate(ideals):
        for j in range(i, d):
            b = ideals[j]
            ab = a | b
            partial = d + supersets[a] + supersets[b] + supersets[ab]
            for k in range(j, d):
                c = ideals[k]
                base = partial + supersets[c] + supersets[a | c] + supersets[b | c] + supersets[ab | c]
                multiplicity = 1 if i == k else 3 if i == j or j == k else 6
                histogram[base] += multiplicity
    require(sum(histogram) == d**3, 'ordered triple count')
    return ((base, count) for base, count in enumerate(histogram) if count)


def distributions():
    levels = fixtures()
    result = []
    for m, representatives in enumerate(levels):
        traces, sizes = Counter(), Counter()
        for pred, aut in representatives.items():
            ideals = enumerate_ideals(pred)
            weight = math.factorial(m) // aut
            sizes[len(ideals)] += weight
            for base, count in trace_histogram(ideals, m):
                traces[base] += weight * count
        result.append((traces, sizes))
    return result


def moment(hist, k):
    return sum(n * base**k for base, n in hist.items())


def contracted(n, p):
    return 0 if n == 0 else 1 + (n-1) % (p-1)


def read_totals(path):
    # Accumulate all four residues independently by stratum, then decode.
    groups = [[[0]*4 for _ in FIELDS] for _ in range(16)]
    counts = [0]*16
    expected = ['i', 'parts', 'parents', 'm', 'r'] + [
        prefix+'p'+str(j) for prefix in ('', 'weight_', 'diag_') for j in range(4)]
    with gzip.open(path, 'rt', encoding='ascii', newline='') as f:
        rows = csv.reader(f)
        require(next(rows) == expected, 'shard header')
        for row in rows:
            i, parts, _, m, r, *residues = map(int, row)
            require(0 <= m <= 15 and m+r == 17 and parts == PARTS[m] and
                    counts[m] == i < parts and len(residues) == 12, 'row identity')
            counts[m] += 1
            for t, x in enumerate(residues):
                groups[m][t//4][t%4] += x
    require(tuple(counts) == PARTS, 'incomplete table')
    modulus = math.prod(PRIMES[:3])
    # W <= D <= H. A stratum counts a subset of the decorated 17-orders,
    # each of which has at most (2**17)**3 ordered triples of ideals.
    upper_bound = P17 << 51
    require(upper_bound < modulus, 'insufficient stratum reconstruction range')
    coefficients = [(modulus//p)*pow(modulus//p, -1, p) for p in PRIMES[:3]]
    totals = []
    for m, group in enumerate(groups):
        values = []
        for vector in group:
            value = sum(a*x for a, x in zip(coefficients, vector)) % modulus
            require(value % PRIMES[3] == vector[3] % PRIMES[3], 'stratum fourth-prime mismatch')
            values.append(value)
        marked, weight, diagonal = values
        require(weight <= diagonal <= marked <= upper_bound, 'stratum bound')
        totals.append(values)
    return totals


def predicted(data, m, r, exponent):
    traces, sizes = data[m]
    return moment(traces, r), sum(sizes.values()), moment(sizes, exponent)


def check(path):
    data = distributions()
    require(len(data) == SMALL+1, 'incorrect reference sizes')
    totals = read_totals(path)
    second = [[1]]
    for n in range(1, 16):
        prev = second[-1]
        second.append([(prev[k-1] if k else 0) + (k*prev[k] if k < n else 0) for k in range(n+1)])
    prime_checks = [0]*3
    for m, observed in enumerate(totals):
        r = 17-m
        lower = [predicted(data, j, r, r+3) for j in range(min(SMALL, m)+1)]
        if m <= SMALL:
            require(tuple(observed) == lower[m], 'exact reconstruction for m={}'.format(m))
        for p in CYCLES:
            j = contracted(m, p)
            if j > SMALL:
                continue
            reference = predicted(data, j, contracted(r,p), contracted(r+3,p))
            for field, applicable in enumerate((m >= p or r >= p, m >= p, m >= p or r+3 >= p)):
                if applicable:
                    require((observed[field]-reference[field]) % p == 0,
                            'prime cycle m={} field={} p={}'.format(m, FIELDS[field], p))
                    prime_checks[field] += 1
        # Invert the core twin-class partition on known sizes, maintaining fixed r.
        twin_free = []
        for c, row in enumerate(lower):
            tf = [value - sum(second[c][k]*twin_free[k][f] for k in range(c))
                  for f, value in enumerate(row)]
            divisor = math.factorial(c)//math.factorial(c//2)
            require(all(v >= 0 and v % divisor == 0 for v in tf), 'small twin-free divisibility')
            twin_free.append(tf)
        if m <= SMALL:
            print('m={}  exact marked, weight and diagonal'.format(m))
            continue
        modulus = 0
        for c in range(SMALL+1, m+1):
            modulus = math.gcd(modulus, second[m][c] * (math.factorial(c)//math.factorial(c//2)))
        residues = [sum(second[m][k] * row[f] for k, row in enumerate(twin_free)) % modulus
                    for f in range(3)]
        require([v % modulus for v in observed] == residues, 'Stirling prediction for m={}'.format(m))
        print('m={}  modulus={}  marked={}  weight={}  diagonal={}'.format(m, modulus, *residues))
    print('Prime-cycle comparisons passed for marked {}, weight {}, diagonal {}.'.format(*prime_checks))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path)
    check(parser.parse_args().table)
