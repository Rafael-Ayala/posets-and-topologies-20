#!/usr/bin/env python3
"""Collect the native worker rows in (core size, shard index) order."""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import tempfile

from assemble import NAMES
from run_shard import shard_path
from verify_residue_table import PARTS

TABLE_SHA256 = '3b21d20f4fa15517f693db3dead00f5de09b04b7b9c1aacd5143891cafbda310'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='directory written by run_shard.py')
    parser.add_argument('output', type=Path, help='destination .csv.gz')
    parser.add_argument('--partial', action='store_true', help='export only finished rows')
    args = parser.parse_args()
    if not args.directory.is_dir():
        parser.error('the input directory does not exist')
    if not args.output.name.endswith('.csv.gz'):
        parser.error('choose a destination ending in .csv.gz')

    worker_header = ','.join(NAMES).encode('ascii')
    count = 0
    sha = hashlib.sha256()
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        candidate = Path(tmp) / 'shards.csv.gz'
        with candidate.open('wb') as dest:
            with gzip.GzipFile(filename='', mode='wb', fileobj=dest, mtime=0, compresslevel=3) as out:
                header = b'i,parts,' + worker_header + b'\n'
                out.write(header)
                sha.update(header)
                for m, parts in enumerate(PARTS):
                    for i in range(parts):
                        path = shard_path(args.directory, m, i)
                        try:
                            lines = path.read_bytes().splitlines()
                        except FileNotFoundError:
                            if args.partial:
                                continue
                            raise
                        if len(lines) != 2 or lines[0] != worker_header:
                            raise ValueError(f'Unexpected worker row at {path}')
                        row = f'{i},{parts},'.encode('ascii') + lines[1] + b'\n'
                        out.write(row)
                        sha.update(row)
                        count += 1
        if count == 0:
            raise ValueError('No completed shards')
        if not args.partial and sha.hexdigest() != TABLE_SHA256:
            raise ValueError('The regenerated table differs from the production census')
        try:
            os.link(candidate, args.output)
        except FileExistsError:
            raise FileExistsError(f'Destination exists. Use a new filename: {args.output}') from None
    print(f'{count} rows, SHA-256 of the uncompressed table {sha.hexdigest()}')


if __name__ == '__main__':
    main()
