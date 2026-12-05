"""Independent fourth fixed-count check by adjoining maximal 5-orbits."""
from functools import cache
from itertools import combinations
from math import comb

P = 5


def rotate(s):
    """Rotate all P-cycles through one step."""
    result = 0
    while s:
        bit = s & -s
        i = bit.bit_length() - 1
        result |= 1 << (i - i % P + (i + 1) % P)
        s ^= bit
    return result


def all_ideals(below, active):
    mask = active
    while True:
        s = mask
        ok = True
        while s:
            bit = s & -s
            if below[bit.bit_length()-1] & ~mask:
                ok = False
                break
            s ^= bit
        if ok:
            yield mask
        if not mask:
            return
        mask = (mask-1) & active


@cache
def invariant_orders(blocks):
    if not blocks:
        return [(0,)*15]
    orders = []
    for i in blocks:
        rest = tuple(b for b in blocks if b != i)
        active = sum(31 << (P*b) for b in rest)
        for below in invariant_orders(rest):
            for d in all_ideals(below, active):
                child = list(below)
                for j in range(P):
                    child[P*i+j] = d
                    d = rotate(d)
                nonmaximal = 0
                for lower in child:
                    nonmaximal |= lower
                # Exactly one choice of the last orbit (least maximal block).
                if all(nonmaximal & (1 << (b*P)) for b in blocks if b < i):
                    orders.append(tuple(child))
    return orders


def ideal_count(below, r):
    size = r*P
    neighbors = list(below[:size])
    for j, lower in enumerate(neighbors.copy()):
        for i in range(size):
            if lower >> i & 1:
                neighbors[i] |= 1 << j
    @cache
    def independent(s):
        if not s:
            return 1
        bit = s & -s
        i = bit.bit_length()-1
        rest = s ^ bit
        return independent(rest) + independent(rest & ~neighbors[i])
    return independent((1 << size) - 1)


def main():
    result = 0
    for k in range(1, 5):
        r = 4-k
        orders = invariant_orders(tuple(range(r)))
        moment = sum(ideal_count(q, r)**k for q in orders)
        result += (-1)**(k-1) * comb(4,k) * moment
        print(f"{r} old orbits, {len(orders)} invariant orders, sum d^{k} = {moment}")
    print("Independent Burnside fixed count F4 =", result)
    assert result == 42967959


if __name__ == "__main__":
    main()
