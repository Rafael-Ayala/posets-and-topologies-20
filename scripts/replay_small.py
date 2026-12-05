#!/usr/bin/env python3
"""End-to-end replay of the C++ harvest for P(10), P(11), and P(12).

Run 'python3 replay_small.py ./direct_kernels'. Uses only Python's standard
library. The independent fixture generator adjoins a maximum, canonically
labels each candidate, and retains one representative per isomorphism type.
Both text and digraph6 harvest interfaces must agree. The supplied digraph6
records deliberately use the reverse vertex order to exercise topological
sorting as well as automorphism computation inside the C++ code.
"""
import argparse
import csv
import itertools
import math
from collections import Counter
from io import StringIO
from pathlib import Path
from subprocess import run

PRIMES = [2305843009213693951, 2305843009213693921, 2305843009213693907, 2305843009213693723]
UNLABELED = [1, 1, 2, 5, 16, 63, 318, 2045, 16999]
LABELED = [1, 1, 3, 19, 219, 4231, 130023, 6129859, 431723379,
           44511042511, 6611065248783, 1396281677105899, 414864951055853499]
CUBIC = {7: 88931884742, 8: 17250697648246, 9: 4759215340095638}


def enumerate_ideals(pred):
    values = [0]
    for i, p in enumerate(pred):
        values.extend([v | (1 << i) for v in values if v & p == p])
    return values


def canonical(pred):
    n = len(pred)
    def signature(i):
        up = [j for j in range(n) if pred[j] & (1 << i)]
        below = [j for j in range(i) if pred[i] & (1 << j)]
        degrees = lambda vertices: tuple(sorted(bin(pred[j]).count('1') for j in vertices))
        return len(below), len(up), degrees(below), degrees(up)
    groups = [tuple(v for _, v in group) for _, group in itertools.groupby(
        sorted((signature(i), i) for i in range(n)), key=lambda item: item[0])]
    best, multiplicity = None, 0
    for blocks in itertools.product(*(itertools.permutations(g) for g in groups)):
        order = sum(blocks, ())
        # Use bytes as lexicographic keys; this replay stops at eight vertices.
        encoded = bytes(sum(1 << j for j, old in enumerate(order[:i]) if pred[v] & (1 << old))
                        for i, v in enumerate(order))
        if best is None or encoded < best:
            best, multiplicity = encoded, 1
        elif encoded == best:
            multiplicity += 1
    return best, multiplicity


def fixtures():
    levels = [{b'': 1}]
    for m in range(1, 9):
        reps = {}
        for pred in levels[-1]:
            for down in enumerate_ideals(pred):
                key, aut = canonical(pred + bytes([down]))
                reps[key] = aut
        assert len(reps) == UNLABELED[m]
        assert sum(math.factorial(m)//aut for aut in reps.values()) == LABELED[m]
        levels.append(reps)
    return levels


def encode_digraph6(pred):
    m = len(pred)
    # Strict comparability relation on the reverse labeling; zero pad to six.
    bits = [bool(pred[m-1-j] & (1 << (m-1-i))) for i in range(m) for j in range(m)]
    bits.extend([False]*(-len(bits) % 6))
    return '&' + chr(63+m) + ''.join(chr(63 + sum(bits[p+j] << (5-j) for j in range(6)))
                                     for p in range(0,len(bits),6))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    binary = str(parser.parse_args().binary.resolve())
    levels = fixtures()
    hist = [Counter() for _ in levels]
    for m, reps in enumerate(levels):
        for pred, aut in reps.items():
            hist[m][len(enumerate_ideals(pred))] += math.factorial(m)//aut
        print(f'm={m}  classes={len(reps):,}  labeled={sum(hist[m].values()):,}',flush=True)
    def moment(m,k):
        return sum(ways*d**k for d,ways in hist[m].items())
    for n in (7,8,9):
        target = n+3
        recovered = n * sum(math.comb(3,k)*moment(n-1,k) for k in range(4))
        diagonal = {}
        for r in range(2,n+1):
            m = n-r
            weighted_lines = [' '.join(map(str,(a,*p))) for p,a in levels[m].items()]
            graph_lines = [encode_digraph6(p) for p in levels[m]]
            rows = []
            for mode,lines in [('--harvest',weighted_lines),('--digraph6',graph_lines)]:
                result = run([binary,mode,str(m),str(r)],input='\n'.join(lines)+'\n',text=True,
                             capture_output=True,check=True)
                rows.append(next(csv.DictReader(StringIO(result.stdout))))
            assert rows[0] == rows[1], (n,r,rows)
            row = rows[0]
            assert (int(row['parents']),int(row['m']),int(row['r'])) == (UNLABELED[m],m,r)
            exact_diagonal = moment(m,r+3)
            diagonal[m] = exact_diagonal
            for j,prime in enumerate(PRIMES):
                assert int(row[f'weight_p{j}']) == LABELED[m] % prime
                assert int(row[f'diag_p{j}']) == exact_diagonal % prime
            # All small fixed-label strata are below every archival prime.
            # This follows from F_r <= G(n,3) and the known small-order anchors.
            subtotal = int(row['p0'])
            assert all(int(row[f'p{j}']) == subtotal for j in range(4))
            recovered += (-1)**r*(r-1)*math.comb(n,r)*subtotal
        assert recovered == CUBIC[n]
        diagonal[n-1] = moment(n-1,4)
        diagonal[n] = recovered
        result = math.comb(target+1,2)*LABELED[target-1] - sum(
            (-1)**(target-m)*math.comb(target-1-m,2)*math.comb(target,m)*v
            for m,v in diagonal.items())
        assert result == LABELED[target]
        print(f'G({n},3)={recovered:,}  P({target})={result:,}  weighted and digraph6 agree',flush=True)


if __name__ == '__main__':
    main()
