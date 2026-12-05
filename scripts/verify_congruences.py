#!/usr/bin/env python3
"""Verify the final P(20), G(17,3), and T(20) against lower-order predictions."""
import argparse
import csv
import hashlib
import math
import re
import runpy
from pathlib import Path


def require(test, message):
    if not test:
        raise ValueError(message)


def verify_mod(label, observed, residue, modulus):
    residue %= modulus
    require(observed % modulus == residue, '{} failed modulo {}'.format(label, modulus))
    return '{} = {} (mod {})'.format(label, residue, modulus)


def fact(n):
    return math.factorial(n)


def choose(n, k):
    return fact(n) // (fact(k) * fact(n - k))


def stirling(n):
    """Both triangular Stirling arrays, with signed numbers of the first kind."""
    first, second = [[1]], [[1]]
    for j in range(1, n + 1):
        left, right = first[-1], second[-1]
        first.append([a - (j - 1) * b for a, b in zip([0] + left, left + [0])])
        second.append([a + k * b for k, (a, b) in enumerate(zip([0] + right, right + [0]))])
    return first, second


def inverse(a, m):
    # Extended Euclid works on Python 3.6.
    r, s, x, y = a, m, 1, 0
    while s:
        q, rem = divmod(r, s)
        r, s, x, y = s, rem, y, x - q * y
    require(r == 1, 'incompatible modular inverse')
    return x % m


def merge(first, second):
    a, m = first
    b, n = second
    d = math.gcd(m, n)
    require((b - a) % d == 0, 'inconsistent congruences')
    n_reduced = n // d
    k = ((b - a) // d) * inverse(m // d, n_reduced) % n_reduced
    return (a + m * k) % (m * n_reduced), m * n_reduced


def stirling_prediction(lower, coeff):
    # Tuffal, Corollary 4.15: the signed transform is divisible by n!/floor(n/2)!.
    n = len(lower)
    modulus = fact(n) // fact(n // 2)
    residue = -sum(c * a for c, a in zip(coeff[n], lower)) % modulus
    return residue, modulus


def read_observations(path):
    values = {}
    for label, number in re.findall(r'^(G\(17,3\)|P\(20\)|T\(20\)) = ([0-9]+)$',
                                    path.read_text(), re.MULTILINE):
        require(label not in values, 'duplicate reported value {}'.format(label))
        values[label] = int(number)
    require(len(values) == 3, 'missing reported value')
    return values['P(20)'], values['G(17,3)'], values['T(20)']


def main(root, observations):
    # Only prior-order quantities enter the expected residues or bounds.
    frozen = runpy.run_path(str(root / 'scripts' / 'assemble.py'))
    labels = frozen['LABELED']
    require(len(labels) == 20, 'need exactly P(0)..P(19)')
    source = root / 'data/moments.csv'
    require(hashlib.sha256(source.read_bytes()).hexdigest() ==
            'eb139efdea5427089520dec628947794f3e8516f4ac564aefeb3c43d8aacc759',
            'lower moment table changed')
    with source.open(newline='') as f:
        rows = list(csv.DictReader(f))
    require([int(v['m']) for v in rows] == list(range(17)), 'lower moment coverage failed')
    third = [int(v['G_m_3']) for v in rows]
    first, second = stirling(20)
    for n in range(1, 20):
        residue, modulus = stirling_prediction(labels[:n], first)
        verify_mod('prior P({})'.format(n), labels[n], residue, modulus)
    for n in range(1, 17):
        residue, modulus = stirling_prediction(third[:n], first)
        verify_mod('prior G({},3)'.format(n), third[n], residue, modulus)
    poset_table = stirling_prediction(labels, first)
    moment_table = stirling_prediction(third, first)
    require(poset_table == (613844017419, 670442572800), 'Tuffal Table 4 mismatch')
    require(moment_table == (2287685078, 8821612800), 'Tuffal Table 5 mismatch')

    # Fixed-poset counts needed for two 7-cycles and four 5-cycles.
    # The two enumerated values on the last line are reproduced by the bundled
    # src/prime_power_certificate.cpp. scripts/orbit_f4_check.py also obtains B4.
    cover8 = int(rows[7]['G_m_1'])
    fixed7 = (labels[14], labels[8] + 126 * cover8)
    fixed5 = (labels[16], labels[12] + 30 * int(rows[11]['G_m_1']),
              153594526449, 42967959)
    p49 = -12 * fixed7[0] - 36 * fixed7[1]
    p625 = -sum(choose(4, k) * 4 ** k * value for k, value in enumerate(fixed5, 1))
    enhanced = merge(merge(poset_table, (p49, 49)), (p625, 625))

    # P = A+1140G. Project G's lower-order congruence into P and intersect it
    # with the P-only result using generalized CRT. Related checks overlap.
    slope, intercept = 1140, frozen['AFFINE']
    p_all, modulus = merge(enhanced, (intercept + slope * moment_table[0],
                                      slope * moment_table[1]))
    require(modulus % slope == 0 and (p_all - intercept) % slope == 0,
            'affine divisibility failed')
    g_all = ((p_all - intercept) // slope) % (modulus // slope)
    topology_offset = sum(s * k for s, k in zip(second[20], labels))
    # Access the three observed values only after all predictions have been fixed.
    p, g, t = read_observations(observations)
    for label, x, pred in [('Tuffal P(20)', p, poset_table), ('Tuffal G(17,3)', g, moment_table),
                            ('two 7-cycles P(20)', p, (p49,49)), ('four 5-cycles P(20)', p, (p625,625)),
                            ('direct P(20) combined', p, enhanced),
                            ('all P(20) combined', p, (p_all, modulus)),
                            ('all G(17,3) combined', g, (g_all, modulus // slope)),
                            ('all T(20) transferred', t, (p_all + topology_offset, modulus))]:
        print(verify_mod(label, x, *pred))

    # Borevich single-cycle contraction on posets and marked orders. In a
    # fixed preorder the p-orbit is either one equivalence class (possibly
    # containing outside points) or an antichain of singleton classes.
    prime_top = (0, 1)
    for prime in (2, 3, 5, 7, 11, 13, 17, 19):
        k = 21 - prime
        verify_mod('cyclic P(20)', p, labels[k], prime)
        if prime <= 17:
            verify_mod('cyclic G(17,3)', g, third[18 - prime], prime)
        arbitrary = sum(s * v for s, v in zip(second[k], labels))
        distinguished = sum(s * v for s, v in zip(second[k - 1], labels[1:]))
        verify_mod('cyclic T(20)', t, arbitrary + distinguished, prime)
        prime_top = merge(prime_top, (arbitrary + distinguished, prime))
    print(verify_mod('direct preorder prime-cycle T(20)', t, *prime_top))

    # All expressly predicted P/T modular cells in the earlier project gate
    # sheet, including overlapping reductions and historically conjectural cells.
    for val, predictions in [(p, [(2019,2520), (8835459,9699690), (202829259,232792560),
                           (202829259,465585120), (202829259,931170240), (1133999499,1862340480),
                           (17895063819,65181916800), (83076980619,195545750400),
                           (11,256), (267,512), (267,1024), (3,27), (57,81), (19,25), (3,49),
                           (10445701899,67044257280), (77489959179,134088514560),
                           (2625171735819,4693098009600)]),
                             (t, [(1154,2520),(2497424,9699690),(167392154,1862340480),
                           (11341435034,65181916800),(20,27),(923888270234,4693098009600)])]:
        for residue, m in predictions:
            verify_mod('archived gate', val, residue, m)
    print(verify_mod('P(19) paper check', labels[19], 163279579, 232792560))
    print(verify_mod('P(20) on the same modulus', p, 202829259, 232792560))
    print('All 18 archived P and 6 archived T modular entries agree.')
    # Integer-convexity extension bound and Shearer upper bound, both independent of G(17,3).
    q, r = divmod(labels[19], labels[18])
    lower = (labels[18] - r)*q*q + r*(q+1)**2 + 2 * labels[19]
    require(lower <= p and p**9 <= labels[19]**10, 'rigorous magnitude bound failed')
    require(p == slope*g + intercept and t == topology_offset+p, 'exact identity failed')
    print('Both exact identities and the independent extension and Shearer bounds passed.')
    # Frozen empirical intervals from GATE_SHEET_P20.md are diagnostics.
    for label, value, low, high in [
            ('P(20)', p, 140.7340730437, 140.7340818223),
            ('T(20)', t, 140.8108047783, 140.8108161439)]:
        x = math.log2(value)
        status = 'inside' if low <= x <= high else 'outside'
        print('log2({}) = {:.12f}, {} the archived forecast [{:.10f}, {:.10f}]'.format(
            label, x, status, low, high))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent.parent
    parser.add_argument('observations', nargs='?', type=Path, default=root / 'data/verification.txt',
                        help='output of verify_residue_table.py (default: data/verification.txt)')
    args = parser.parse_args()
    main(root, args.observations)
