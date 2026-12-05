#!/usr/bin/env python3
"""Verify a compact P(20) shard table with the frozen production assembler. Python 3.6+."""
import argparse
import csv
import gzip
import hashlib
import importlib.util
import io
import json
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'data'
PARTS = (1,) * 10 + (8, 64, 512, 32768, 131072, 307200)
ASSEMBLER_SHA256 = 'dea88c32bed0de98ee448acf300035e4f706617268c86029bb81e27ea2c6fa40'
REFERENCE_SHA256 = '994913fb774afbe91d2e9829c712bd6763e62b059c6363e219c298904377bdfc'


def require_digest(path, expected):
    sha = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            sha.update(block)
    if sha.hexdigest() != expected:
        raise ValueError('SHA-256 mismatch for {}'.format(path))


def load_assembler():
    path = HERE / 'assemble.py'
    require_digest(path, ASSEMBLER_SHA256)
    spec = importlib.util.spec_from_file_location('p20_production_assembler', str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TableShard:
    """Expose one compact row as the two-line CSV consumed by assemble.verify_row."""
    def __init__(self, m, i, parts, header, values):
        self.name = 'shard-{}-{}-of-{}.csv'.format(m, i, parts)
        self.csv = header + ','.join(values) + '\n'

    def open(self, newline=''):
        return io.StringIO(self.csv, newline=newline)

    def __str__(self):
        return self.name


def read_table(path, assembler, counts):
    groups = [assembler.Stratum(parts) for parts in PARTS]
    expected_header = ['i', 'parts'] + assembler.NAMES
    native_header = ','.join(assembler.NAMES) + '\n'
    opener = gzip.open if path.suffix.lower() == '.gz' else open
    with opener(str(path), 'rt', encoding='ascii', newline='') as stream:
        reader = csv.reader(stream, strict=True)
        if next(reader, None) != expected_header:
            raise ValueError('{} has an unexpected header. Expected {}'.format(path, ','.join(expected_header)))
        for values in reader:
            try:
                if len(values) != len(expected_header) or not all(v.isdigit() for v in values):
                    raise ValueError('expected {} unsigned decimal fields'.format(len(expected_header)))
                i, parts, m = int(values[0]), int(values[1]), int(values[3])
                if not (0 <= m < len(PARTS) and parts == PARTS[m] and 0 <= i < parts):
                    raise ValueError('invalid canonical shard m={} i={} parts={}'.format(m, i, parts))
                shard = TableShard(m, i, parts, native_header, values[2:])
                row = assembler.verify_row(shard)
                assembler.check_reference(shard, row, counts)
                groups[m].add(shard, row)
            except ValueError as exc:
                raise ValueError('{} line {}: {}'.format(path, reader.line_num, exc))
    return groups


def topology_count(posets):
    """T(n) = sum_k S(n,k) P(k), counting partitions into indistinguishability classes."""
    n = len(posets) - 1
    stirling = [1] + [0] * n
    for size in range(1, n + 1):
        for k in range(size, 0, -1):
            stirling[k] = k * stirling[k] + stirling[k - 1]
        stirling[0] = 0
    return sum(s * p for s, p in zip(stirling, posets))


def final_values(assembler, groups):
    marked = {17 - m: g.marked for m, g in enumerate(groups)}
    diagonal = {m: g.diagonal for m, g in enumerate(groups)}
    frontier, count = assembler.assembly(20, assembler.LABELED[19], assembler.G16, marked, diagonal)
    # These four final guards reside in the frozen assembler's CLI entry point.
    if count - 1140 * frontier != assembler.AFFINE:
        raise ValueError('Erne-Stege assembly disagrees with independent affine constant')
    if frontier % 8821612800 != 2287685078:
        raise ValueError('G(17,3) disagrees with Tuffal Table 5')
    if count % 117327450240000 != 68328543870219:
        raise ValueError('P(20) disagrees with the combined congruence')
    if count < 1726701604209195886970206125534963379281687 or count ** 9 > assembler.LABELED[19] ** 10:
        raise ValueError('P(20) outside the proved interval')
    if topology_count(assembler.LABELED) != 689054943207246404281592791142107048261:
        raise ValueError('Stirling transform disagrees with the published T(19)')
    return frontier, count, topology_count(assembler.LABELED + (count,))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path, help='canonical residue table (.csv or .csv.gz)')
    parser.add_argument('--parent-reference', type=Path, default=DATA / 'm15-parents.tsv',
                        help='archived 307200-row parent-count TSV (default: data/m15-parents.tsv)')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--partial', action='store_true', help='verify available rows and report coverage only')
    mode.add_argument('--compare-complete', '--complete', metavar='PATH', type=Path,
                      default=DATA / 'COMPLETE', help='compare with this finalizer receipt (default: data/COMPLETE)')
    parser.add_argument('--print-strata', action='store_true',
                        help='print the reconstructed CSV of exact stratum totals')
    args = parser.parse_args()
    if args.partial and args.print_strata:
        parser.error('--print-strata requires a complete table')

    assembler = load_assembler()
    require_digest(args.parent_reference, REFERENCE_SHA256)
    counts = assembler.read_parent_reference(args.parent_reference)
    groups = read_table(args.table, assembler, counts)
    summary = []
    present = 0
    for m, group in enumerate(groups):
        nrows = len(group.indices)
        present += nrows
        if group.marked > assembler.LABELED[17] << 51:
            raise ValueError('m={} partial marked total exceeds the full moment bound'.format(m))
        if group.check_complete(m):
            summary.append('m={} checked all {} shards, {} classes'.format(m, group.parts, group.parents))
        else:
            summary.append('m={} {}/{} shards, {} classes'.format(m, nrows, group.parts, group.parents))
    if args.partial:
        print('\n'.join(summary))
        print('Verified coverage {} of {} canonical shards'.format(present, sum(PARTS)))
        return
    if present != sum(PARTS):
        raise ValueError('Final verification requires all {} canonical shards; found {}. '
                         'Use --partial to display coverage.'.format(sum(PARTS), present))
    frontier, count, topologies = final_values(assembler, groups)
    summary.extend(['G(17,3) = {}'.format(frontier), 'P(20) = {}'.format(count)])
    receipt = '\n'.join(summary) + '\n'
    if args.compare_complete and args.compare_complete.read_bytes() != receipt.encode('ascii'):
        raise ValueError('Recomputed verification summary differs from {}'.format(args.compare_complete))
    expected = json.loads((DATA / 'expected_values.json').read_text())
    for label, value in (('G(17,3)', frontier), ('P(20)', count), ('T(20)', topologies)):
        if value != int(expected[label]):
            raise ValueError('Reconstruction differs from the reported ' + label)
    if args.print_strata:
        writer = csv.writer(sys.stdout, lineterminator='\n')
        writer.writerow(('m', 'r', 'parts', 'parents', 'weight', 'diagonal', 'marked'))
        for m, g in enumerate(groups):
            writer.writerow((m, 17-m, g.parts, g.parents, g.weight, g.diagonal, g.marked))
        return
    sys.stdout.write(receipt)
    print('T(20) = {}'.format(topologies))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, EOFError, csv.Error) as exc:
        sys.exit(str(exc))
