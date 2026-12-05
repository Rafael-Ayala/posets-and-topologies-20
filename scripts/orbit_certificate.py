"""Verify finite calculations for two congruences for P(20), using Python 3."""
from collections import Counter
from itertools import combinations, product
from math import factorial

P = (
    1, 1, 3, 19, 219, 4231, 130023, 6129859, 431723379, 44511042511,
    6611065248783, 1396281677105899, 414864951055853499,
    171850728381587059351, 98484324257128207032183, 77567171020440688353049939,
    83480529785490157813844256579, 122152541250295322862941281269151,
    241939392597201176602897820148085023, 646099441937791106493755218560442089979,
)


def natural_orders(n, below=()):
    """Generate transitively closed orders compatible with 0,1,...,n-1."""
    if len(below) == n:
        yield below
        return
    for ideal in ideals(below):
        yield from natural_orders(n, below + (ideal,))


def ideals(below):
    return [s for s in range(1 << len(below))
            if all(not (s >> i & 1) or (pred & s) == pred for i, pred in enumerate(below))]


def linear_extensions(below):
    count = [1]
    for s in range(1, 1 << len(below)):
        count.append(sum(count[s ^ (1 << i)] for i, pred in enumerate(below)
                         if (s >> i & 1) and not (s & pred)))
    return count[-1]


def covers_on_fixed_pair(n):
    """Count labeled orders on n in which two specified labels form a cover."""
    k = n - 2
    totals = Counter()
    cardinalities = Counter()
    for below in natural_orders(k):
        full = (1 << k) - 1
        downsets = ideals(below)
        extensions = []
        for upset in (full ^ d for d in downsets):
            common_lower = full
            for i, pred in enumerate(below):
                if upset >> i & 1:
                    common_lower &= pred
            extensions.extend((d, upset) for d in downsets if not d & ~common_lower)
        # Impose a<b. Each old one-point extension must be valid, lower(a)
        # must be contained in lower(b), upper(b) in upper(a), and no old
        # vertex may lie strictly between a and b.
        oriented = sum(not ((da & ~db) | (ub & ~ua) | (ua & db))
                       for da, ua in extensions for db, ub in extensions)
        e = linear_extensions(below)
        totals[e] += oriented
        cardinalities[e] += 1
    # An abstract shape contributes e/|Aut| naturally labeled copies.
    # The relabeling multiplier per copy is k!/e.
    def relabel(hist):
        assert all(v * factorial(k) % e == 0 for e, v in hist.items())
        return sum(v * factorial(k) // e for e, v in hist.items())
    assert relabel(cardinalities) == P[k]
    return 2 * relabel(totals)


def two_covers_on_four():
    edges = tuple(combinations(range(4), 2))
    result = 0
    valid = 0
    for states in product(range(3), repeat=len(edges)):
        relation = set()
        for (a, b), s in zip(edges, states):
            if s:
                relation.add((a, b) if s == 1 else (b, a))
        if any((a, d) not in relation for a, b in relation for c, d in relation if b == c):
            continue
        valid += 1
        covers = {(a, b) for a, b in relation
                  if not any((a, c) in relation and (c, b) in relation for c in range(4))}
        result += bool(covers & {(0, 1), (1, 0)}) and bool(covers & {(2, 3), (3, 2)})
    assert valid == P[4]
    return result


def signed_stirling_row(n):
    row = [1]
    for j in range(n):
        row = [a - j*b for a, b in zip([0] + row, row + [0])]
    return row


def main():
    for n in range(14, 21):
        cover_count = covers_on_fixed_pair(n - 12)
        fixed_two_cycles = P[n - 12] + 126 * cover_count
        r7 = (-12 * P[n - 6] - 36 * fixed_two_cycles) % 49
        print(f"n={n}  C({n - 12})={cover_count}  P(n) mod 49 = {r7}")
        if n < 20:
            assert r7 == P[n] % 49
    d4 = two_covers_on_four()
    t125 = 3 * 4**2 * d4 * 30**2 % 125
    r5 = (t125 - sum(a*b for a, b in zip(signed_stirling_row(20), P))) % 125
    print(f"D4={d4}  twin-free count mod 125 = {t125}  P(20) mod 125 = {r5}")
    old_modulus, old_residue = 670442572800, 613844017419
    matches = [x for x in range(old_residue, 35 * old_modulus, old_modulus)
               if x % 49 == r7 and x % 125 == r5]
    assert len(matches) == 1
    print(f"P(20) = {matches[0]} mod {35 * old_modulus}")


if __name__ == "__main__":
    main()
