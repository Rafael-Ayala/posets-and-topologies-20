#!/usr/bin/env python3
"""Time the original and new cubic harvest on complete small-order streams.

Compile benchmark_complete.cpp and direct_kernels.cpp in the same directory
with C++17 and -O3. Provide paths to both executables and an empty/existing
fixture directory. Use --target 13 or --target 14 as desired. Each method reads
the same digraph6 data format and computes automorphism orders. Fixtures and the
already-known, lower-order input moments are prepared before timing starts.
"""
from argparse import ArgumentParser
from csv import DictReader
from io import StringIO
from math import comb, prod
from pathlib import Path
from statistics import median
from subprocess import run
from time import perf_counter

PRIMES = [2305843009213693951, 2305843009213693921, 2305843009213693907, 2305843009213693723]
EXPECTED = {12: 4759215340095638, 13: 1847052091786573078, 14: 999208523732653011302}
LABELED = {11: 1396281677105899, 12: 414864951055853499, 13: 171850728381587059351,
           14: 98484324257128207032183}
FOURTH = {8: 737514693909586, 9: 287683670494241806, 10: 156296388449456749858}
COUNTS = [1, 1, 2, 5, 16, 63, 318, 2045, 16999, 183231, 2567284]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('worker', type=Path)
    parser.add_argument('timing_helper', type=Path)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--target', choices=sorted(EXPECTED), type=int, default=13)
    parser.add_argument('--repeats', type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('--repeats must be positive')
    worker,helper = str(args.worker.resolve()),str(args.timing_helper.resolve())
    base = args.directory.resolve()
    base.mkdir(parents=True,exist_ok=True)
    n = args.target - 3
    names = [base / f'fixture_{m}.d6' for m in range(n)]
    if any(not path.is_file() for path in names):
        run([helper,'generate',str(n-1),str(base)],check=True)
    blocks = [f.read_bytes() for f in names]
    assert [b.count(b'\n') for b in blocks] == COUNTS[:n]
    unique = int(run([helper,'unique',str(n-1)],input=blocks[-1],check=True,capture_output=True).stdout)
    modulus = prod(PRIMES)
    factors = [modulus//p * pow(modulus//p,-1,p) for p in PRIMES]
    old_times,new_times = [],[]
    for _ in range(args.repeats+1):
        start = perf_counter()
        old = int(run([helper,'single',str(n-1)],input=blocks[-1],check=True,capture_output=True).stdout)
        old_times.append(perf_counter()-start)
        start = perf_counter()
        value = unique
        diagonal = {}
        for r in range(2,n+1):
            m = n-r
            data = run([worker,'--digraph6',str(m),str(r)],input=blocks[m],check=True,capture_output=True).stdout
            row = next(DictReader(StringIO(data.decode())))
            assert int(row['parents']) == COUNTS[m]
            subtotal = sum(int(row[f'p{j}'])*c for j,c in enumerate(factors)) % modulus
            diagonal[m] = sum(int(row[f'diag_p{j}'])*c for j,c in enumerate(factors)) % modulus
            value += (-1)**r * (r-1) * comb(n,r)*subtotal
        new_times.append(perf_counter()-start)
        assert value == old == EXPECTED[args.target], (old,value)
        diagonal[n] = value
        diagonal[n-1] = FOURTH[n-1]
        target = args.target
        answer = comb(target+1,2)*LABELED[target-1] - sum(
            (-1)**(target-m)*comb(target-1-m,2)*comb(target,m)*v
            for m,v in diagonal.items())
        assert answer == LABELED[target], answer
    old_t,new_t = median(old_times[1:]),median(new_times[1:])
    print(f'P({args.target})={answer:,} cubic frontier G({n},3)={old:,}  ' +
          f'old {old_t:.6f} s  new {new_t:.6f} s  factor {old_t/new_t:.3f}')


if __name__=='__main__':
    main()
