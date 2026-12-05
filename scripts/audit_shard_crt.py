#!/usr/bin/env python3
"""Validate every CRT prime subset on the final P(20) shard table. Python 3.8+."""
import argparse
import gzip
import hashlib
import itertools
import math
import re
from fractions import Fraction
from pathlib import Path


PRIMES = (2305843009213693951, 2305843009213693921,
          2305843009213693907, 2305843009213693723)
PARTS = (1,) * 10 + (8, 64, 512, 32768, 131072, 307200)
P17 = 122152541250295322862941281269151
HIST_SHA = 'f27de5b782a2dd9a2c230359f38f52d1e32712768962b8936edeb2f6179503f6'
TABLE_SHA = '3b21d20f4fa15517f693db3dead00f5de09b04b7b9c1aacd5143891cafbda310'
HEADER = ['i', 'parts', 'parents', 'm', 'r'] + [
    prefix + 'p' + str(i) for prefix in ('', 'weight_', 'diag_') for i in range(4)]
PAIRS = tuple(itertools.combinations(range(4), 2))
TRIPLES = tuple(itertools.combinations(range(4), 3))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def histogram(path):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == HIST_SHA, 'Historical histogram checksum mismatch')
    weight = [1] + [0] * 15
    diagonal = [1] + [0] * 15
    for line in data.decode('ascii').splitlines():
        header = re.fullmatch(r'd-histogram for n=(\d+):', line)
        if header:
            m = int(header.group(1))
        item = re.fullmatch(r'\s*d=(\d+):\s*(\d+)', line)
        if item:
            ideals, count = map(int, item.groups())
            weight[m] += count
            diagonal[m] += count * ideals ** (20 - m)
    return weight, diagonal


def garner(indices):
    # Independent mixed-radix CRT. Production uses a direct sum of CRT factors.
    previous = 1
    steps = []
    for index in indices:
        prime = PRIMES[index]
        steps.append((index, prime, previous, pow(previous, -1, prime)))
        previous *= prime
    return previous, steps


def lift(lanes, steps):
    x = lanes[steps[0][0]]
    for index, prime, previous, inverse in steps[1:]:
        x += previous * (((lanes[index] - x) * inverse) % prime)
    return x


def chain_coefficient(r, threshold):
    """Upper bound on H_r(Q)/d^(r+3) for a lattice with d >= threshold ideals."""
    # In a linear extension of J(Q), a uniform rank is ceil(d*U) for U uniform
    # on [0,1]. For the three ideal traces the normalized number of common upper
    # bounds is at most the smallest normalized upper rank among the traces.
    # With sorted complementary uniforms A>=B>=C, Eq. (3)'s bracket / d is
    # at most 1 + 7/d + A + 2B + 4C. The ordered-uniform monomial expectation
    # E[A^i B^j C^k] = 6 / ((k+1)(j+k+2)(i+j+k+3)), by integration.
    const = Fraction(threshold + 7, threshold)
    result = 0
    for i in range(r + 1):
        for j in range(r - i + 1):
            for k in range(r - i - j + 1):
                a = r - i - j - k
                coeff = math.comb(r, i) * math.comb(r - i, j) * math.comb(r - i - j, k)
                moment = Fraction(6, (k + 1) * (j + k + 2) * (i + j + k + 3))
                result += coeff * 2**j * 4**k * const**a * moment
    return min(result, Fraction(8**r))


def marked_upper(m, weight, diagonal, pair_lift, min_pair, coefficients):
    r = 17 - m
    basic, splits = coefficients[m]
    # Every core has at least m+1 ideals (prefixes of a linear extension).
    upper = (diagonal * basic.numerator) // basic.denominator
    if upper >= pair_lift + min_pair:
        # For d < t use d^(r+3) <= (t-1)^(r+3) and total weight W.
        # For d >= t use the whole shard diagonal and the sharper coefficient.
        for t, coefficient in splits:
            upper = min(upper, int(weight * (t-1)**(r+3) * basic + diagonal * coefficient))
    return upper


def ideals(pred):
    return [s for s in range(1 << len(pred))
            if all(not (s & (1 << i)) or (pred[i] & s) == pred[i] for i in range(len(pred)))]


def natural_orders(n):
    # Append the last point in a linear extension, choosing its predecessor ideal.
    orders = [()]
    for _ in range(n):
        orders = [pred + (s,) for pred in orders for s in ideals(pred)]
    return orders


def labeled_orbits(n):
    # n <= 6. Use literal permutations to count all distinct labelings, retaining
    # one natural labeling of each isomorphism class for the direct calculation.
    permutations = list(itertools.permutations(range(n)))
    seen = set()
    for pred in natural_orders(n):
        if pred in seen:
            continue
        all_labelings = set()
        for perm in permutations:
            renamed = [0] * n
            for i in range(n):
                renamed[perm[i]] = sum(1 << perm[j] for j in range(n) if pred[i] & (1 << j))
            all_labelings.add(tuple(renamed))
        seen.update(p for p in all_labelings if all(mask < (1 << j) for j, mask in enumerate(p)))
        yield pred, len(all_labelings)


def direct_brackets(n):
    # H_r(Q) sums [d + t(X) + t(Y) + t(Z) + t(X U Y) + t(X U Z)
    # + t(Y U Z) + t(X U Y U Z)]^r over ordered ideal triples, with
    # t(U) the number of ideals containing U. This implements that definition.
    histogram = {}
    labels = classes = 0
    for pred, weight in labeled_orbits(n):
        classes += 1
        labels += weight
        lattice = ideals(pred)
        supersets = {v: sum(v & w == v for w in lattice) for v in lattice}
        for x, y, z in itertools.combinations_with_replacement(lattice, 3):
            b = (len(lattice) + supersets[x] + supersets[y] + supersets[z]
                 + supersets[x | y] + supersets[x | z] + supersets[y | z] + supersets[x | y | z])
            multiplicity = 1 if x == z else 3 if x == y or y == z else 6
            histogram[b] = histogram.get(b, 0) + multiplicity * weight
    require(classes == (1, 1, 2, 5, 16, 63, 318)[n], 'Small quotient class count mismatch')
    require(labels == (1, 1, 3, 19, 219, 4231, 130023)[n], 'Small quotient label count mismatch')
    return histogram


def certify_pair_totals(sums, extra_lifts, pair_moduli, verbose):
    # Apply a p-cycle to the m labeled vertices of a core, fixing the r
    # distinguished minima and every ideal label. Every nonfixed configuration
    # occurs in a p-tuple. In a fixed order the cycled vertices are mutually
    # incomparable and have identical relations to every fixed vertex; collapse
    # them to one vertex. Its fixed ideals contain either all of the orbit or
    # none. This gives precisely the configurations over a labeled (m-p+1)-core.
    small_primes = (2, 3, 5, 7, 11, 13)
    quotients = {}
    for m in range(len(PARTS)):
        constraints = []
        for prime in small_primes:
            n = m - prime + 1
            if not 1 <= n <= 6:
                continue
            if n not in quotients:
                quotients[n] = direct_brackets(n)
            residue = sum(w * pow(b, 17-m, prime) for b, w in quotients[n].items()) % prime
            require(sums[m][0] % prime == residue, 'Independent cycle residue mismatch at m={}, p={}'.format(m, prime))
            constraints.append((prime, residue))
        modulus = math.prod(q for q, _ in constraints)
        # For each of the six pair products M, the true stratum sum equals
        # sum(least lifts) + M*K with K >= 0 (all terms nonnegative). Since
        # all independent residues match, modulus divides K. Our sum of per-row
        # upper bounds, computed using the smallest M, applies to every pair.
        require(all(math.gcd(M, modulus) == 1 for M in pair_moduli), 'Noncoprime certificate modulus')
        require(extra_lifts[m] < modulus, 'Small quotient residues do not rule out all extra pair lifts')
        if constraints and verbose:
            print('  m={} maximum extra lifts={} modulus={} residues={}'.format(
                  m, extra_lifts[m], modulus, ','.join('{} mod {}'.format(v,p) for p,v in constraints)))


def final_values(sums, histogram_path, weights, diagonals):
    data = histogram_path.with_name('moments.csv').read_bytes()
    require(hashlib.sha256(data).hexdigest() ==
            'eb139efdea5427089520dec628947794f3e8516f4ac564aefeb3c43d8aacc759',
            'Historical moment table checksum mismatch')
    historical = {v[0]:v[1:] for line in data.splitlines()[1:] for v in [tuple(map(int, line.split(b',')))]}
    g16 = historical[16]
    g17 = 17*sum(math.comb(3,k)*g16[k] for k in range(4))
    for m, (marked, _, _) in enumerate(sums):
        r = 17-m
        g17 += (-1)**r * (r-1) * math.comb(17,r) * marked
    p18 = 241939392597201176602897820148085023
    p19 = 646099441937791106493755218560442089979
    diagonal_sum = sum((-1)**m * math.comb(20,m)*math.comb(19-m,2)*diagonals[m] for m in range(16))
    p20 = 210*p19 + 1140*g17 - 14535*g16[4] - diagonal_sum
    stirling = [1] + [0]*20
    for n in range(1,21):
        for k in range(n,0,-1):
            stirling[k] = k*stirling[k] + stirling[k-1]
        stirling[0] = 0
    t20 = sum(s*p for s,p in zip(stirling, weights+[g16[0],P17,p18,p19,p20]))
    return g17, p20, t20


def audit(table, histogram_path, pair=None):
    weights, diagonals = histogram(histogram_path)
    groups = {s: garner(s) for s in PAIRS + TRIPLES + ((0, 1, 2, 3),)}
    min_pair = min(groups[s][0] for s in PAIRS)
    max_pair = max(groups[s][0] for s in PAIRS)
    min_triple = min(groups[s][0] for s in TRIPLES)
    require((P17 << 51) < min_triple, 'Triple modulus is too small')
    coefficients = {}
    for m in range(16):
        r = 17 - m
        thresholds = (32, 64, 128, 256, 512, 1024)
        coefficients[m] = (chain_coefficient(r, m+1),
                           [(t, chain_coefficient(r, t)) for t in thresholds])
    sums = [[0] * 3 for _ in PARTS]
    maxima = [0] * 3
    ambiguous = [0] * len(PARTS)
    singles = [0] * 3
    extra_lifts = [0] * len(PARTS)
    rows = 0
    proper = [0] * len(PARTS)
    source_hash = hashlib.sha256()
    output_hash = hashlib.sha256()
    indices = pair if pair is not None else tuple(range(4))
    used_pairs = (pair,) if pair is not None else PAIRS
    require(pair is None or pair in PAIRS, 'Unknown prime pair')
    expected_coordinates = ((m, i) for m, n in enumerate(PARTS) for i in range(n))
    with gzip.open(table, 'rb') as stream:
        header = next(stream)
        require(header.decode('ascii').rstrip('\n').split(',') == HEADER, 'Unexpected CSV header')
        source_hash.update(header)
        for raw in stream:
            if pair is None:
                source_hash.update(raw)
            values = raw.split(b',')
            require(len(values) == len(HEADER), 'Bad field count')
            i, n, parents, m, r = map(int, values[:5])
            require((m, i) == next(expected_coordinates, None) and n == PARTS[m] and
                    r == 17-m and parents >= 0, 'Invalid geometry at row {}'.format(rows+1))
            reconstructed = []
            for j, name in enumerate(('marked', 'weight', 'diagonal')):
                # Pair-only mode converts just the two selected residue fields.
                # The other half can be blanked out without changing this run.
                lanes = {k:int(values[5+4*j+k]) for k in indices}
                require(all(0 <= lanes[k] < PRIMES[k] for k in indices), 'Invalid residue')
                x = lift(lanes, groups[indices][1])
                require(all(x % PRIMES[k] == lanes[k] for k in indices), 'Single-lane mismatch')
                if pair is None:
                    if x < min(PRIMES):
                        singles[j] += 1
                    for subset in PAIRS + TRIPLES:
                        require(lift(lanes, groups[subset][1]) == x,
                                'CRT disagreement at m={} i={} {} group {}'.format(m, i, name, subset))
                sums[m][j] += x
                maxima[j] = max(maxima[j], x)
                reconstructed.append(x)
            marked, weight, diagonal = reconstructed
            output_hash.update(('{},{},{},{},{},{}\n'.format(m,i,parents,marked,weight,diagonal)).encode('ascii'))
            require(parents <= weight <= min(weights[m], parents*math.factorial(m)) < min_pair,
                    'Weight violates a-priori bound')
            require(weight*(m+1)**(r+3) <= diagonal <= min(diagonals[m], weight << (m*(r+3))),
                    'Diagonal violates a-priori bound')
            require(weight*((m+1) << r)**3 <= marked <= min(P17 << 51, weight << (m*r+51)),
                    'Marked subtotal violates a-priori bound')
            # The smallest pair gives the weakest uniqueness test. Count whether at
            # least one other lift of its (nonnegative) representative is permitted.
            upper = marked_upper(m, weight, diagonal, marked, min_pair, coefficients)
            require(marked <= upper, 'Marked subtotal violates the chain upper bound')
            if marked + min_pair <= upper:
                ambiguous[m] += 1
                additional = (upper - marked) // min_pair
                proper[m] = max(proper[m], additional)
                extra_lifts[m] += additional
            rows += 1
    require(next(expected_coordinates, None) is None, 'Incomplete grid')
    if pair is None:
        require(source_hash.hexdigest() == TABLE_SHA, 'Final table checksum mismatch')
    for m, (_, weight, diagonal) in enumerate(sums):
        require((weight, diagonal) == (weights[m], diagonals[m]), 'Historical anchor mismatch')
    if pair is None:
        print('Independent fixed-cycle stratum certificates from directly enumerated quotient posets')
    certify_pair_totals(sums, extra_lifts, [groups[s][0] for s in used_pairs], verbose=pair is None)
    g17, p20, t20 = final_values(sums, histogram_path, weights, diagonals)
    if pair is not None:
        print('Pair {}{} independently certified {} shard subtotals'.format(*pair, 3*rows))
    print('Reconstructed rows SHA-256 (ASCII m,i,parents,marked,weight,diagonal with LF and no header)', output_hash.hexdigest())
    print('G(17,3) =', g17)
    print('P(20) =', p20)
    print('T(20) =', t20)
    if pair is not None:
        print('PASS')
        return
    print('Uncompressed table SHA-256', source_hash.hexdigest())
    print('Canonical shards', rows)
    print('Shard subtotals (marked, weight, diagonal)', 3*rows)
    print('Prime indices 0 through 3', *PRIMES)
    print('Smallest and largest two-prime products', min_pair, max_pair)
    print('Smallest three-prime product', min_triple)
    print('All four leave-one-prime-out reconstructions agreed for every subtotal')
    print('All six two-prime reconstructions agreed for every subtotal')
    print('All three disjoint 2+2 partitions agreed for every subtotal')
    print('All one-prime residues agree after reducing the independently recovered values')
    print('Subtotals smaller than each individual prime (marked, weight, diagonal)', *singles)
    print('Largest exact shard subtotals (marked, weight, diagonal)', *maxima)
    print('Weights with pair-only uniqueness from the weight bound', rows)
    print('Diagonals with pair-only uniqueness from positive sums and published stratum anchors', rows)
    print('Marked subtotals with pair-only uniqueness from chain bounds', rows-sum(ambiguous))
    print('Rows where the chain bound admits a second lift (m: count, maximum extra lifts)')
    for m, n in enumerate(ambiguous):
        if n:
            print('  {}: {}, {}'.format(m, n, proper[m]))
    print('All 471634 marked subtotals are uniquely determined by each of the six prime pairs with the independent anchors')
    print('All shard subtotals have a proved unique lift from any three primes under the production bounds')
    print('PASS')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path, help='final shards.csv.gz')
    parser.add_argument('histogram', type=Path, help='archived reference/d_histograms.txt')
    parser.add_argument('--pair', choices=('01','02','03','12','13','23'),
                        help='parse just this pair of residue fields for each statistic; do not use the other fields or the full input checksum')
    args = parser.parse_args()
    selected = tuple(map(int, args.pair)) if args.pair is not None else None
    audit(args.table, args.histogram, selected)
