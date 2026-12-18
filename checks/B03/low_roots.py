"""Exact verification of the full low root kernels in arities five and six.

Run python -B low_roots.py with shape_elimination.py in the same directory.
No dimension tables or dependencies outside the Python standard library
are used. Distinct atom labels are shared with shape_elimination.py.
"""

from collections import Counter
from functools import cache
from itertools import product
from math import comb
from shape_elimination import eliminate, labelled_system, merge, mul, root

if not __debug__:
    raise SystemExit("Run without -O to retain the checks.")


def rank(rows):
    """Row rank over Q by fraction-free elimination using integer pivots."""
    pivots = {}
    for source in rows:
        row = {j: c for j, c in source.items() if c}
        while row:
            j = min(row)
            if j not in pivots:
                pivots[j] = row
                break
            row = eliminate(row, pivots[j], j)
    return len(pivots)


def trees_and_roots(n):
    """Start with distinct labelled leaves. Merge until one tree remains."""
    forests = {tuple((i,) for i in range(n))}
    roots = set()
    for size in range(n, 1, -1):
        if size == 4:
            for forest in forests:
                for j, v in enumerate(forest):
                    roots.add(root(v, *(forest[:j] + forest[j + 1:])))
        forests = {tuple(sorted(group, key=repr))
                   for old in forests for group in merge(old)}
    return sorted((u[0] for u in forests), key=repr), sorted(roots, key=repr)


@cache
def words(t):
    """Associative plus expansion scaled by 2^(number of leaves - 1)."""
    if len(t) == 1:
        return (t,)
    return tuple(w for a, b in product(words(t[0]), words(t[1]))
                 for w in (a + b, b + a))


def expanded_root(key):
    """Expand R(v;a,b,c) in unordered word pairs, with common scale 2^(n-2)."""
    v, x, y, z = key
    row = Counter()
    for a, b, c in ((x, y, z), (y, z, x), (z, x, y)):
        ab = mul(a, b)
        for left, right, sign in ((ab, mul(c, v), 1), (c, mul(ab, v), -1)):
            for u, w in product(words(left), words(right)):
                row[mul(u, w)] += sign
    return {k: v for k, v in row.items() if v}


def check(n, dim):
    trees, roots = trees_and_roots(n)
    # There is no Jordan identity on a branch of a quartic root here:
    # a branch has at most n-3 <= 3 leaves.
    expanded = {r: expanded_root(r) for r in roots}
    rank_r = rank(expanded.values())
    dim_pairs = sum(comb(n, j) * dim[j] * dim[n - j]
                    for j in range(1, n)) // 2
    word_rank = rank(Counter(words(t)) for t in trees)
    # Multiplication of the symmetric pairs surjects onto the Jordan words.
    # Its kernel contains im R by the polarized Jordan identity. Thus
    # word_rank <= dim P(n) <= dim_pairs - rank_r. Equality proves that
    # the word expansion embeds P(n), and that the R rank is exact.
    assert word_rank + rank_r == dim_pairs
    dim[n] = word_rank
    if n < 5:
        assert len(roots) == rank_r
        return

    indices = {r: i for i, r in enumerate(roots)}
    rows = []
    for relation in labelled_system(n):
        composite = Counter()
        for tree, scalar in relation.items():
            for key, value in expanded[tree].items():
                composite[key] += scalar * value
        # Equality over Z. By the already checked branch embeddings this
        # annihilation holds in Sym^2 Jord itself, not just in word pairs.
        assert not any(composite.values())
        rows.append({indices[r]: c for r, c in relation.items() if c})

    low_rank = rank(rows)
    assert low_rank + rank_r == len(roots)
    quintics = 10 if n == 5 else 150
    rank5 = rank(rows[:quintics])
    print(f"{n:2d} {len(roots):6d} {dim_pairs:9d} {word_rank:6d} {rank_r:7d}"
          f" {quintics:7d} {len(rows)-quintics:7d} {rank5:8d} {low_rank:10d}")
    assert (len(roots), dim_pairs, word_rank, low_rank) == {
        5: (40, 85, 55, 10), 6: (420, 585, 330, 165)
    }[n]


if __name__ == "__main__":
    dimensions = {1: 1}
    print(" n  dim C  dim Sym2  dim P  rank R      Q5      Q6  rank Q5   rank low")
    for n in range(2, 7):
        check(n, dimensions)
    print("Multilinear word embedding ranks", list(dimensions.values()))
    print("All root composites vanish over Z. The low columns span ker R over Q.")
