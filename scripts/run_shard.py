#!/usr/bin/env python3
"""Run one genposetg partition and save its marked, weight and diagonal residues."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

from assemble import Stratum, verify_row
from verify_residue_table import PARTS


def shard_path(directory, m, i):
    return directory / f'm{m:02d}' / f'shard-{m}-{i}-of-{PARTS[m]}.csv'


def check_row(path):
    row = verify_row(path)
    m, _, parts = row[:3]
    if parts == 1:
        group = Stratum(parts)
        group.add(path, row)
        group.check_complete(m)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('m', type=int, help='number of core points, 0 to 15')
    parser.add_argument('i', type=int, help='zero-based canonical shard index')
    parser.add_argument('directory', type=Path, help='output directory shared by all shards')
    parser.add_argument('--generator', default='genposetg')
    parser.add_argument('--worker', default='./census')
    args = parser.parse_args()
    m, i = args.m, args.i
    if not (0 <= m < len(PARTS) and 0 <= i < PARTS[m]):
        parser.error('shard index outside the canonical partition')

    target = shard_path(args.directory, m, i)
    if target.exists():
        check_row(target)
        print('Already complete', target)
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        candidate = Path(tmp) / target.name
        with candidate.open('wb') as out:
            if m == 0:
                # One empty order, with automorphism group of order one.
                subprocess.run([args.worker, '--harvest', '0', '17'],
                               input=b'1\n', stdout=out, check=True)
            else:
                command = [args.generator, str(m), 't']
                if PARTS[m] > 1:
                    command += ['m', str(i), str(PARTS[m])]
                with subprocess.Popen(command, stdout=subprocess.PIPE) as gen:
                    try:
                        subprocess.run([args.worker, '--digraph6', str(m), str(17-m)],
                                       stdin=gen.stdout, stdout=out, check=True)
                    finally:
                        gen.stdout.close()
                    if gen.wait():
                        raise RuntimeError('genposetg failed')
        check_row(candidate)
        try:
            os.link(candidate, target)
        except FileExistsError:
            if candidate.read_bytes() != target.read_bytes():
                raise RuntimeError(f'Concurrent runs disagree on {target}')
    print(target)


if __name__ == '__main__':
    main()
