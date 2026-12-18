"""Multilinear Beck relations on three through six distinct old letters.

Run python -B operator_relations.py with python-flint. The integer relation
columns are reduced modulo 101. The last rank is computed independently by
acting on one fresh letter in the associative plus algebra.
"""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb
from flint import nmod_mat

if not __debug__:
    raise SystemExit("Run without -O to retain the checks.")

PRIME = 101


def omit(labels, used):
    return "".join(c for c in labels if c not in used)


@cache
def words(labels):
    """A word is an ordered list of singleton or unordered pair blocks."""
    if not labels:
        return ((),)
    return tuple(("".join(block),) + tail
                 for size in (1, 2) for block in combinations(labels, size)
                 for tail in words(omit(labels, block)))


@cache
def shapes(n):
    """Commutative binary tree shapes in the order of ten_flags.rooted."""
    if n == 1:
        return ("s",)
    trees = {tuple(sorted((a, b), key=str)) for j in range(1, n)
             for a in shapes(j) for b in shapes(n - j)}
    return tuple(sorted(trees, key=str))


def label(tree, letters):
    if isinstance(tree, str):
        return next(letters)
    return tuple(label(t, letters) for t in tree)


def add(result, coefficient, *factors):
    """Add a signed tensor product of noncommutative polynomials."""
    for entries in product(*(factor.items() for factor in factors)):
        word = ()
        scalar = coefficient
        for monomial, c in entries:
            word += monomial
            scalar *= c
        result[word] += scalar


@cache
def L(tree):
    """The lift L_((ab)c) using the first composite input at a binary root."""
    if isinstance(tree, str):
        return {(tree,): 1}
    u, c = tree
    if isinstance(u, str) and isinstance(c, str):
        return {("".join(sorted(tree)),): 1}
    if isinstance(u, str):
        u, c = c, u
    a, b = u
    result = Counter()
    add(result, 1, L(u), L(c))
    add(result, 1, L((b, c)), L(a))
    add(result, 1, L((a, c)), L(b))
    add(result, -1, L(b), L(c), L(a))
    add(result, -1, L(a), L(c), L(b))
    return {w: z for w, z in result.items() if z}


def relation(a, b, c):
    result = Counter()
    for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
        add(result, 1, L((x, y)), L(z))
        add(result, -1, L(z), L((x, y)))
    return {w: n for w, n in result.items() if n}


def heads(labels):
    """All labellings of triples ordered by nonincreasing positive weights."""
    n = len(labels)
    for a in range(n - 2, 0, -1):
        for b in range(min(a, n - a - 1), 0, -1):
            c = n - a - b
            if not 1 <= c <= b:
                continue
            for trees in product(shapes(a), shapes(b), shapes(c)):
                for perm in permutations(labels):
                    it = iter(perm)
                    yield relation(*(label(t, it) for t in trees))


def contexts(labels):
    """Split each complementary word at every gap to get both outer factors."""
    for n in range(3, len(labels)):
        for used in combinations(labels, n):
            for row in heads("".join(used)):
                for outside in words(omit(labels, used)):
                    for cut in range(len(outside) + 1):
                        left, right = outside[:cut], outside[cut:]
                        yield {left + w + right: c for w, c in row.items()}


def insert(row, pivots):
    """Sparse incremental elimination over F_101."""
    row = {j: n % PRIME for j, n in row.items() if n % PRIME}
    while row:
        pivot = min(row)
        coeff = row[pivot]
        if pivot not in pivots:
            inverse = pow(coeff, -1, PRIME)
            pivots[pivot] = {j: n * inverse % PRIME for j, n in row.items()}
            return
        for j, n in pivots[pivot].items():
            c = (row.get(j, 0) - coeff * n) % PRIME
            if c:
                row[j] = c
            else:
                row.pop(j, None)


def expansion_rank(basis, labels):
    """Each operator is applied to a fresh mark '*', retaining one orientation.

    Suppressing the common denominator 2^j, a singleton acts by the sum of
    left and right multiplication. A pair also has both internal orders.
    """
    columns = {w: i for i, w in enumerate(
        w for w in permutations(labels + "*") if w < w[::-1])}
    matrix = nmod_mat(len(basis), len(columns), PRIME)
    for i, word in enumerate(basis):
        terms = [("*",)]
        for block in reversed(word):
            terms = [v for u in terms for t in permutations(block)
                     for v in (u + t, t + u)]
        assert len(terms) == len(set(terms)) == 2 ** len(labels)
        for v in terms:
            if v < v[::-1]:
                matrix[i, columns[v]] = 1
    return matrix.rank()


def check(n, envelope, minimal):
    labels = "abcdef"[:n]
    basis = words(labels)
    assert len(set(basis)) == len(basis)
    # Give shorter tensor words precedence in the pivot order.
    index = {w: i for i, w in enumerate(sorted(basis, key=lambda w: (len(w), w)))}
    pivots = {}
    for row in contexts(labels):
        insert({index[w]: c for w, c in row.items()}, pivots)
    lower = len(pivots)
    for row in heads(labels):
        insert({index[w]: c for w, c in row.items()}, pivots)
    full = len(pivots)
    marked = expansion_rank(basis, labels)
    print(f"{n:2d} {len(basis):7d} {lower:8d} {full:6d} {full-lower:5d} {marked:7d}",
          flush=True)
    # The commutator relations lie in the kernel over Q. Each modular rank
    # is a lower bound over Q. Saturation fixes both the total rank and dim E.
    assert full + marked == len(basis)
    # A proper context is a sum of T r E using lifts of E in the suffix.
    # If the suffix contains another relation, take that one as r and move
    # the rest to the prefix. The remaining suffix is strictly shorter.
    # The resulting upper bound uses only the already proved lower weights.
    proper_bound = sum(comb(n, j) * minimal[j] * comb(n-j, a)
                       * len(words(labels[:a])) * envelope[n-j-a]
                       for j in range(3, n) for a in range(n-j+1))
    assert lower == proper_bound
    assert (full - lower, marked) == {3: (1, 11), 4: (3, 55),
                                      5: (10, 330), 6: (45, 2345)}[n]
    envelope[n] = marked
    minimal[n] = full - lower
    L.cache_clear()


if __name__ == "__main__":
    print(" j   words contexts    all  gain  marked")
    # There are no relations on fewer than three old inputs.
    envelope = {0: 1, 1: 1, 2: 3}
    minimal = {}
    for n in range(3, 7):
        check(n, envelope, minimal)
    print("The F_101 ranks attain the rational upper bounds in every weight.")
