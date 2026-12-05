#!/usr/bin/env python3
"""Compare the census with the previously recorded predictions and moment criteria.

Source windows are from the project's new_frontiers/GATE_SHEET_P20.md and the
PREREG_LEFT_2_PREDICTION, COUNTEXP_1_v2, GAL_1 and MOON_2 protocols.
Standard-library Python 3.6+. Only theorem-grade failures abort the program.
"""
import argparse
import math
import runpy
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from verify_congruences import choose, read_observations, require, stirling


def flag(test):
    return 'inside' if test else 'outside'


def window(label, value, lower, upper):
    print('{} = {:.12f}, {} [{}, {}]'.format(label, value, flag(lower <= value <= upper), lower, upper))


def determinant(matrix):
    data = [[Fraction(entry) for entry in row] for row in matrix]
    result = Fraction(1)
    for k in range(len(data)):
        pivot = next((i for i in range(k, len(data)) if data[i][k]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != k:
            data[k], data[pivot] = data[pivot], data[k]
            result = -result
        diag = data[k][k]
        result *= diag
        for i in range(k + 1, len(data)):
            factor = data[i][k] / diag
            for j in range(k + 1, len(data)):
                data[i][j] -= factor * data[k][j]
    return result


def hankel(seq, k):
    return determinant([seq[i:i+k] for i in range(k)])


def sign(value):
    return '+' if value > 0 else '-' if value < 0 else '0'


def main(root, observations):
    lower = runpy.run_path(str(root / 'scripts' / 'assemble.py'))['LABELED']
    p, _, t = read_observations(observations)
    _, partitions = stirling(20)
    top = [sum(a*b for a, b in zip(row, lower)) for row in partitions[:-1]] + [t]
    offset = sum(a*b for a, b in zip(partitions[-1], lower))
    require(offset == 126643745380427487217552665065418985232015, 'topology offset failed')
    floor = 41 * lower[-1] + 169 * math.factorial(19)
    ceiling = 5505024 * lower[-1]
    require(floor <= p <= ceiling and floor+offset <= t <= ceiling+offset, 'LS0 bounds failed')
    print('Both exact LS0 window inequalities passed for P and T.')
    logp, logt = math.log2(p), math.log2(t)
    window('P log2, July instrument', logp, 140.7340730437, 140.7340818223)
    window('T log2, July instrument', logt, 140.8108047783, 140.8108161439)
    for label, value, digits, binary in [('P', p, '23183', '110101001110'),
                                          ('T', t, '244', '1110000010001001')]:
        ok = (str(value).startswith(digits) and bin(value)[2:].startswith(binary)
              and value.bit_length() == 141 and len(str(value)) == 43)
        print('{} forecast of decimal {}, binary {}, 141 bits and 43 digits: {}'.format(
            label, digits, binary, 'matches' if ok else 'misses'))
    window('P log2, rival formula', logp, 140.76, 141.08)
    window('P log2, saddle model', logp, 140.721716, 140.757184)
    window('saddle model increment', logp-math.log2(lower[-1])-11.25, 0.546692, 0.582160)

    poset = list(lower) + [p]
    scaled = [Fraction(v, math.factorial(i)) for i, v in enumerate(poset)]
    ds = None
    for label, sequence in [('P', poset), ('P/n!', scaled), ('T', top)]:
        dets = [hankel(sequence, k) for k in range(1, 12)]
        shifted = [hankel(sequence[1:], k) for k in range(1, 11)]
        toeplitz = determinant([[sequence[10+i-j] for j in range(11)] for i in range(11)])
        require(toeplitz == -dets[-1], 'column reversal identity failed')
        print('{} exact Hankel signs at depths 1..11 = {}, shifted 1..10 = {}, '
              'centered Toeplitz at depth 11 = {}'.format(
                  label, ''.join(map(sign, dets)), ''.join(map(sign, shifted)), sign(toeplitz)))
        zero_corner = list(sequence)
        zero_corner[-1] = 0
        bound = -hankel(zero_corner, 11) / dets[-2]
        if label in ('P','P/n!'):
            scale = math.factorial(20) if label == 'P/n!' else 1
            print('{} threshold from prior moments, ceiling = {}, observed P exceeds it = {}'.format(
                label, math.ceil(bound*scale), p > math.ceil(bound*scale)))
        if label == 'P/n!':
            ds = [Fraction(1)] + dets
    shift_bound = 1954445562653874805029465855773424499590606
    print('P exceeds the registered odd-quadrature lower threshold {} = {}'.format(shift_bound, p > shift_bound))
    prediction = Decimal('2.317629336023748471389822e42') <= p <= Decimal('2.320863158239991919076483e42')
    print('P {} archived MOON_2 empirical interval [2.317629336023748471389822e42, '
          '2.320863158239991919076483e42]'.format(flag(prediction)))
    if ds[11] > 0:
        def delta(k):
            return math.log2(scaled[2*k] * ds[k] / ds[k+1])
        d8, d9, d10 = [delta(k) for k in (8,9,10)]
        incr = d10 - d9
        rho = incr / (d9-d8)
        projection = d10 + incr * rho / (1-rho) if rho != 1 else float('inf')
        print('GAL_1 delta9 = {:.12f}, delta10 = {:.12f}, rising = {}'.format(d9, d10, d10 > d9))
        print('GAL_1 rho9 = {:.12f}, below one = {}'.format(rho, rho < 1))
        window('GAL_1 delta10, frozen F3', d10, 6.666, 6.692)
        window('GAL_1 updated limiting-value projection, frozen F4', projection, 7.1, 7.9)
    else:
        print('The normalized P Hankel fails the positivity premise for GAL_1.')
    # Forward differences ending at order 20. The bound of July's CONJECTURE_P
    # section 1.6 was observed through k=8 and its uniform extrapolation is
    # testable at k=9. It is distinct from the explicitly tabulated mod-81 test.
    def predicted(k, step, modulus):
        return -sum((-1)**(k-j)*choose(k, j)*lower[20-(k-j)*step] for j in range(k)) % modulus
    ok_two = all(predicted(k, 1, 2**min(k, 20-k)) == p % (2**min(k, 20-k))
                 for k in range(21))
    print('Two-adic finite-difference bound, all 21 cells ending at 20 match = {}'.format(ok_two))
    passes = []
    for k in range(1, 10):
        modulus = 3**((k+1)//2)
        expected = predicted(k, 2, modulus)
        if expected == p % modulus:
            passes.append(k)
        else:
            residual = (p - expected) % modulus
            print('Three-adic step-two conjectural extension missed at start {}, k={}: '
                  'predicted {} mod {}, observed {}, difference {} mod {}'.format(
                      20-2*k, k, expected, modulus, p % modulus, residual, modulus))
    print('Three-adic step-two orders that passed = {}'.format(passes))
    print('Combined proof-grade prediction mod 243 = {}, observed = {}'.format(
        185655994110219 % 243, p % 243))
    print('P mod 343 = {}, T mod 343 = {}. The July affine forms left the digit E7 unspecified.'.format(
        p % 343, t % 343))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent.parent
    parser.add_argument('observations', nargs='?', type=Path, default=root / 'data/verification.txt',
                        help='output of verify_residue_table.py (default: data/verification.txt)')
    args = parser.parse_args()
    main(root, args.observations)
