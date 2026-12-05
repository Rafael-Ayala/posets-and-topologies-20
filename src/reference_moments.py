#!/usr/bin/env python3
"""Exact small-order test of the minimum-set reduction for G(n,3).

Run with python3 src/reference_moments.py. The target counts come from generating all
labeled posets through six points. These tests use arbitrary-precision integers.
The Python code illustrates the mathematics, not the production throughput.
"""
from math import comb


def labeled_posets(n):
    """Enumerate strict orders on a fixed label set by deleting its last label."""
    if n == 0:
        yield ()
        return
    for parent in labeled_posets(n - 1):
        m = n - 1
        limit = 1 << m
        ideals = [mask for mask in range(limit) if all(
            not (mask & (1 << v)) or not (parent[v] & ~mask) for v in range(m))]
        for lower in ideals:
            for complement_upper in ideals:
                upper = (limit - 1) ^ complement_upper
                if lower & upper:
                    continue
                if all(not (upper & (1 << v)) or not (lower & ~parent[v])
                       for v in range(m)):
                    yield tuple(parent[v] | ((1 << m) if upper & (1 << v) else 0)
                                for v in range(m)) + (lower,)


def count_antichains(pred):
    """Directly count subsets of pairwise incomparable vertices."""
    return sum(all(not (mask & (1 << v) and mask & p) for v, p in enumerate(pred))
               for mask in range(1 << len(pred)))


class IdealLattice:
    def __init__(self, pred):
        n = len(pred)
        self.ideals = [mask for mask in range(1 << n) if all(
            not (mask & (1 << v)) or not (p & ~mask) for v, p in enumerate(pred))]
        self.index = {mask: i for i, mask in enumerate(self.ideals)}
        self.d = len(self.ideals)
        self.full = (1 << n) - 1
        linear_extension = sorted(range(n), key=lambda v: bin(pred[v]).count('1'))
        self.edges = [[(self.index[mask ^ (1 << v)], i)
                       for i, mask in enumerate(self.ideals)
                       if mask & (1 << v) and (mask ^ (1 << v)) in self.index]
                      for v in linear_extension]

    def transform(self, values, up=False, inverse=False):
        """Sparse zeta/Möbius transform on the distributive lattice of ideals."""
        result = values.copy()
        edges = reversed(self.edges) if up != inverse else self.edges
        for stage in edges:
            for small, large in stage:
                source, target = (large, small) if up else (small, large)
                result[target] += -result[source] if inverse else result[source]
        return result


def pair_sum(lattice, f, constant, power, join):
    """Sum (constant + f(I) + f(J) + f(I join/meet J))**power."""
    transformed = []
    inverse = []
    for exponent in range(power + 1):
        values = [value ** exponent for value in f]
        transformed.append(lattice.transform(values, up=not join))
        inverse.append(lattice.transform(values, up=join, inverse=True))
    total = 0
    for constant_power in range(power + 1):
        left = power - constant_power
        coefficient = comb(power, constant_power) * constant ** constant_power
        for p in range(left + 1):
            for q in range(p, left - p + 1):
                e = left - p - q
                multiplicity = comb(left, p) * comb(left - p, q) * (1 if p == q else 2)
                total += coefficient * multiplicity * sum(
                    a*b*c for a, b, c in zip(transformed[p], transformed[q], inverse[e]))
    return total


def marked_minima_kernel(pred, r):
    """Count triples of ideals across extensions by r fixed minimal labels."""
    lattice = IdealLattice(pred)
    if r == 2:
        below = lattice.transform([1] * lattice.d)
        return pair_sum(lattice, below, lattice.d, 3, join=False)
    above = lattice.transform([1] * lattice.d, up=True)
    result = 0
    for y in lattice.ideals:
        g = [above[i] + above[lattice.index[w | y]] for i, w in enumerate(lattice.ideals)]
        result += pair_sum(lattice, g, g[lattice.index[0]], r, join=True)
    return result


def main():
    previous_moments = [1, 1, 1, 1]
    # Independent direct sums for all n, classifying by the actual minimum count
    # also tests every r-marked coefficient, rather than only the final sum.
    for n in range(1, 7):
        moments = [0, 0, 0, 0]
        fixed_minima = [0] * (n + 1)
        for pred in labeled_posets(n):
            d = count_antichains(pred)
            for k in range(4):
                moments[k] += d ** k
            for r, p in enumerate(pred, 1):
                if p != 0:
                    break
                fixed_minima[r] += d ** 3
        unique = n * sum(comb(3, k) * v for k, v in enumerate(previous_moments))
        recovered = unique
        for r in range(2, n + 1):
            subtotal = sum(marked_minima_kernel(q, r) for q in labeled_posets(n-r))
            assert subtotal == fixed_minima[r], (n, r, subtotal, fixed_minima[r])
            recovered += (-1)**r * (r - 1) * comb(n, r) * subtotal
        assert recovered == moments[3], (n, recovered, moments[3])
        print(f'n={n}: P={moments[0]:,}, G(n,3)={recovered:,}', flush=True)
        previous_moments = moments


if __name__ == '__main__':
    main()
