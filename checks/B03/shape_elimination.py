"""Exact tree elimination for the class-five quartic root quotient.

Run with Python 3.10 or later, without -O. Only the standard library is used.
All row operations are over Q, implemented with primitive integer vectors.
An atom is a fixed (possibly composite) input, with its own distinct label.
No relation within an individual atom is imposed.
"""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import gcd


if not __debug__:
    raise SystemExit("Run without -O to keep the checks enabled.")


def mul(a, b):
    """Canonical non-planar binary product."""
    return (a, b) if repr(a) <= repr(b) else (b, a)


@cache
def shapes(n):
    """Unlabelled binary trees. The single leaf is ()."""
    if n == 1:
        return ((),)
    return tuple(sorted({mul(a, b)
                         for j in range(1, n // 2 + 1)
                         for a in shapes(j) for b in shapes(n - j)}))


@cache
def weight(tree):
    return 1 if not tree else weight(tree[0]) + weight(tree[1])


BRANCHES = tuple(t for n in range(1, 6) for t in shapes(n))


def atom_lists(n, size):
    for trees in combinations_with_replacement(BRANCHES, size):
        if sum(map(weight, trees)) == n:
            yield trees


def root(v, a, b, c):
    """The distinguished input is first. The other three are symmetric."""
    return (v,) + tuple(sorted((a, b, c), key=repr))


def root_shapes(n):
    return {root(v, a, b, c)
            for v in BRANCHES
            for a, b, c in combinations_with_replacement(BRANCHES, 3)
            if sum(map(weight, (v, a, b, c))) == n}


def merge(entries):
    """All groupings that multiply exactly two named entries."""
    for i, j in combinations(range(len(entries)), 2):
        rest = tuple(v for k, v in enumerate(entries) if k not in (i, j))
        yield rest + (mul(entries[i], entries[j]),)


def quintics(entries):
    """Root part of the quintic, with all choices of the unordered pair."""
    for i, j in combinations(range(5), 2):
        p, q = entries[i], entries[j]
        a, b, c = (t for k, t in enumerate(entries) if k not in (i, j))
        row = Counter({root(mul(p, q), a, b, c): 1})
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            row[root(z, mul(x, y), p, q)] += 1
            row[root(mul(x, y), p, q, z)] -= 1
        yield row


def sextics(entries):
    """Root part of the sextic. Polarize the four occurrences of x."""
    for v, y in permutations(entries, 2):
        others = tuple(e for e in entries if e not in (v, y))
        row = Counter()
        for a, b, c, d in permutations(others):
            ab = mul(a, b)
            row[root(v, mul(ab, c), d, y)] += 1
            row[root(v, mul(ab, y), c, d)] -= 2
            row[root(v, mul(a, mul(b, y)), c, d)] += 1
            row[root(v, ab, mul(c, d), y)] -= 1
            row[root(v, mul(c, y), ab, d)] += 1
        yield row


@cache
def labelled_system(size):
    # (i,) is a labelled atom. Two children denote a product of atoms.
    inputs = tuple((i,) for i in range(size))
    if size == 5:
        rows = list(quintics(inputs))
    else:
        assert size == 6
        rows = [row for grouping in merge(inputs) for row in quintics(grouping)]
        rows.extend(sextics(inputs))
    assert len(rows) == {5: 10, 6: 180}[size]
    return rows


def system(atoms):
    """Keep separate coordinates for disjoint, distinctly named subtrees."""
    def expand(t):
        if len(t) == 1:
            return atoms[t[0]]
        return mul(expand(t[0]), expand(t[1]))

    coordinates = {}
    labels = []
    rows = []
    for row in labelled_system(len(atoms)):
        vector = {}
        for key, value in row.items():
            if not value:
                continue
            if key not in coordinates:
                tree = root(*(expand(b) for b in key))
                if max(map(weight, tree)) > 5:
                    coordinates[key] = None
                else:
                    coordinates[key] = len(labels)
                    labels.append(tree)
            col = coordinates[key]
            if col is not None:
                vector[col] = value
        if vector:
            rows.append(vector)
    return labels, rows


def eliminate(row, pivot, col):
    """Cancel one coordinate by invertible rational row operations."""
    a, b = pivot[col], row[col]
    scale = gcd(a, b)
    a, b = a // scale, b // scale
    out = {j: a * c for j, c in row.items()}
    for j, c in pivot.items():
        out[j] = out.get(j, 0) - b * c
    common = gcd(*out.values())
    return {j: c // common for j, c in out.items() if c}


def killable(labels, rows, zero):
    """Project away known zeros and find coordinate lines in the row span."""
    active = {j for j, shape in enumerate(labels) if shape not in zero}
    if not active:
        return set()
    pivots = {}
    for source in rows:
        row = {j: c for j, c in source.items() if j in active}
        while row:
            col = min(row)
            if col not in pivots:
                pivots[col] = row
                break
            row = eliminate(row, pivots[col], col)
    for col in sorted(pivots, reverse=True):
        row = pivots[col]
        for j in sorted(row):
            if j != col and j in pivots and j in row:
                row = eliminate(row, pivots[j], j)
        pivots[col] = row
    # Every nonpivot column is free, so a coordinate line occurs precisely
    # when the corresponding reduced pivot row has no other entry.
    return {labels[j] for j, row in pivots.items() if len(row) == 1}


def close(systems, zero):
    """Each proved coordinate transports to every labelling of its shape."""
    zero = set(zero)
    while True:
        previous = len(zero)
        for labels, rows in systems:
            zero.update(killable(labels, rows, zero))
        if len(zero) == previous:
            return zero


def check(n):
    universe = root_shapes(n)
    five, six = ([system(atoms) for atoms in atom_lists(n, size)]
                 for size in (5, 6))
    for labels, rows in five + six:
        assert set(labels) <= universe
    first = close(five, set())
    final = close(five + six, first)
    result = len(universe), len(five), len(first), len(six), len(final)
    print(f"{n:6d}" + "".join(f"{x:11d}" for x in result))
    assert result == {13: (96, 33, 87, 24, 92),
                      14: (113, 39, 108, 36, 113),
                      15: (121, 52, 118, 45, 121)}[n], result
    if n == 13:
        x = ()
        p = mul(x, x)
        b = mul(p, p)
        c = mul(b, x)
        seed = root(x, c, c, p)
        assert universe - final == {seed, root(b, c, p, p),
                                    root(b, b, b, x), root(x, b, b, b)}
        assert close(five + six, final | {seed}) == universe
    else:
        assert final == universe


if __name__ == "__main__":
    print("weight      roots    5-lists    zero(5)    6-lists  zero(5+6)")
    for n in (13, 14, 15):
        check(n)
    print("Exact elimination over Q verified. Weights 14 and 15 vanish.")
    print("The four residual shapes and the spanning orbit in weight 13 agree.")
