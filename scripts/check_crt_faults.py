"""Fault controls for the saved CRT verifier, using the archive's first row."""
import argparse
import functools
import gzip
import itertools
import tempfile
from pathlib import Path
import audit_shard_crt as crt


def run(table, hist):
    crt.chain_coefficient = functools.lru_cache(None)(crt.chain_coefficient)
    with gzip.open(table, 'rt') as stream:
        header = next(stream)
        original = next(stream).strip().split(',')
    with tempfile.TemporaryDirectory() as tmp:
        fixture = Path(tmp) / 'fixture.csv.gz'
        def check(values, pair, expected):
            with gzip.open(fixture, 'wt') as out:
                out.write(header)
                out.write(','.join(values) + '\n')
            try:
                crt.audit(fixture, hist, pair)
            except ValueError as e:
                if expected not in str(e):
                    raise
            else:
                raise RuntimeError('A one-row fixture unexpectedly passed')
        check(original, None, 'Incomplete grid')
        for start in (5,9,13):
            for size in (1,2):
                for changed in itertools.combinations(range(4), size):
                    values = original.copy()
                    for k in changed:
                        values[start+k] = str((int(values[start+k])+1) % crt.PRIMES[k])
                    check(values, None, 'CRT disagreement')
        for pair in crt.PAIRS:
            values = original.copy()
            for start in (5,9,13):
                for k in set(range(4))-set(pair):
                    values[start+k] = 'unused-nonnumeric'
            check(values, pair, 'Incomplete grid')
    print('Clean first canonical row passed arithmetic and reached the short-fixture coverage guard.')
    print('All 12 single-lane and 18 double-lane +1 perturbations failed at the CRT comparison.')
    print('All six isolated prime pairs accepted arithmetic with the other residues replaced by nonnumeric text.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path)
    parser.add_argument('histogram', type=Path)
    args = parser.parse_args()
    run(args.table, args.histogram)
