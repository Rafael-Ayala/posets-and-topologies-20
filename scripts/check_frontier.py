#!/usr/bin/env python3
"""Check the production 14- and 15-point kernels against two finite counting oracles.

Run with the compiled direct_kernels.cpp executable as the sole argument.
The executable is called once per test case and input format.
"""
import argparse
import csv
import itertools
import math
import subprocess
from io import StringIO
from pathlib import Path

PRIMES = (2305843009213693951, 2305843009213693921,
          2305843009213693907, 2305843009213693723)


def count_from_traces(covers, r):
    """Try every ordered triple of old ideals and every upset for one minimum."""
    m = len(covers)
    full = (1 << m) - 1
    ideals = [v for v in range(1 << m) if all(v & (1 << j) == 0 or v & p == p
                                               for j, p in enumerate(covers))]
    upsets = [full ^ v for v in ideals]
    # If an old trace meets the upset above a minimum, its ideal must contain
    # that minimum. Otherwise both membership choices are possible.
    choices = {trace: [1 if trace & up else 2 for up in upsets] for trace in ideals}
    marked = 0
    for a, b, c in itertools.product(ideals, repeat=3):
        one = sum(i*j*k for i, j, k in zip(choices[a], choices[b], choices[c]))
        marked += one**r
    return len(ideals), marked


def graph_counts(m, r, leaves):
    """Count using all 3-by-r graphs for an antichain or chain below an antichain."""
    antichain = broom = 0
    for graph in itertools.product(range(1 << r), repeat=3):
        # An edge records that a new minimum is absent from that ideal.
        # At one old vertex choose its three ideal memberships and the set of
        # minima below it. An edge forbids choosing both incident memberships.
        allowed = []
        for memberships in range(8):
            forbidden = 0
            for j in range(3):
                if memberships & (1 << j):
                    forbidden |= graph[j]
            allowed.extend((memberships, minima) for minima in range(1 << r)
                           if minima & forbidden == 0)
        antichain += len(allowed)**m

        # For x<=y, the ideal memberships at y must be a subset of x's;
        # the new minima below x must be a subset of those below y.
        successors = [[j for j, (cy, ry) in enumerate(allowed)
                       if cy & ~cx == 0 and rx & ~ry == 0] for cx, rx in allowed]
        # Fix the greatest chain point. Its leaves have independent states.
        counts = [len(later)**leaves for later in successors]
        for _ in range(m-leaves-1):
            counts = [sum(counts[j] for j in later) for later in successors]
        broom += sum(counts)
    return antichain, broom


def dual(covers):
    """Reverse both the order relation and the labels to keep natural labeling."""
    m = len(covers)
    return [sum(1 << (m-1-j) for j in range(m) if covers[j] & (1 << (m-1-i)))
            for i in range(m)]


def digraph6(covers):
    """Encode the Hasse arcs after reversing the vertex labels."""
    m = len(covers)
    bits = [bool(covers[m-1-j] & (1 << (m-1-i))) for i in range(m) for j in range(m)]
    bits.extend([False]*(-len(bits) % 6))
    return '&' + chr(63+m) + ''.join(
        chr(63 + sum(bits[i+j] << (5-j) for j in range(6))) for i in range(0, len(bits), 6))


def check(binary, name, covers, r, aut, expected):
    m = len(covers)
    d, marked = expected
    weight = math.factorial(m) // aut
    totals = (weight*marked, weight, weight*d**(r+3))
    answer = {'parents': 1, 'm': m, 'r': r}
    for label, total in zip(('', 'weight_', 'diag_'), totals):
        answer.update({label+'p'+str(j): total % p for j, p in enumerate(PRIMES)})
    records = [('--harvest', ' '.join(map(str, (aut, *covers)))),
               ('--digraph6', digraph6(covers))]
    for mode, line in records:
        result = subprocess.run([str(binary), mode, str(m), str(r)], input=line+'\n',
                                text=True, capture_output=True, check=True)
        rows = list(csv.DictReader(StringIO(result.stdout)))
        if len(rows) != 1 or {k: int(v) for k, v in rows[0].items()} != answer:
            raise ValueError(f'{name} m={m} {mode}: expected {answer}, got {rows}')
    print(f'm={m} r={r} {name} ideals={d} aut={aut} H={marked}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    binary = parser.parse_args().binary.resolve()
    for m in (14, 15):
        r = 17-m
        leaves = 10
        stem = m-leaves
        chain = [0] + [1 << i for i in range(m-1)]
        fork = chain[:-1] + [1]
        broom = chain[:stem] + [1 << (stem-1)]*leaves
        anti_count, broom_count = graph_counts(m, r, leaves)
        # Check that both oracles coincide for these shapes on four points.
        anti4, broom4 = graph_counts(4, r, 2)
        if ((16, anti4) != count_from_traces([0]*4, r)
                or (6, broom4) != count_from_traces([0,1,2,2], r)):
            raise ValueError('the two independent oracles disagree on a four-point fixture')
        check(binary, 'chain', chain, r, 1, count_from_traces(chain, r))
        check(binary, 'antichain', [0]*m, r, math.factorial(m), (1 << m, anti_count))
        check(binary, 'chain plus isolated point', chain[:-1]+[0], r, 1,
              count_from_traces(chain[:-1]+[0], r))
        forward, backward = count_from_traces(fork, r), count_from_traces(dual(fork), r)
        # Exchanging the three ideal traces with the r boundary filters
        # transposes the incidence graph and dualizes the core. At r=3
        # this preserves the count. At r=2 these two fixtures distinguish
        # the directions of the input relation.
        if (forward[1] == backward[1]) != (r == 3):
            raise ValueError('unexpected behavior of the fork and its order dual')
        check(binary, 'asymmetric fork', fork, r, 1, forward)
        check(binary, 'dual fork', dual(fork), r, 1, backward)
        check(binary, 'chain below ten incomparable points', broom, r, math.factorial(leaves),
              (stem + (1 << leaves), broom_count))
    print('PASS: 12 frontier fixtures, 24 native executions, all 12 residue fields per execution.')


if __name__ == '__main__':
    main()
