"""Check the sign-corner class used for old quadratic substitutions.

The old tensor algebra has words in x,y and empty word 1 (the string "").
Write P(a,b)=a tensor b+b tensor a and M(u,v)=u tensor v-v tensor u.
Thus P(a,a) is twice a pure tensor. Use P(a,b), a<=b, and M(u,v), u<v,
in lexicographic order. On the normalized bar E_+ tensor N, this program
tests a seven-coordinate linear functional in bidegree (3,2).

Run with Python 3.10 or later. The calculation uses exact integers only.
"""
from collections import Counter
from itertools import product


ONE = ""
SUPPORT = {
    (ONE, "y", ONE, "yxxx"),
    (ONE, "y", "x", "yxx"),
    ("y", "y", ONE, "xxx"),
    ("y", "y", "x", "xx"),
    (ONE, "yx", ONE, "yxx"),
    ("y", "yx", ONE, "xx"),
    ("yx", "yx", ONE, "x"),
}


def ell(a, b, u, v):
    """Value on [P(a,b) | M(u,v)], including the sign of ordering u,v."""
    a, b = sorted((a, b))
    if u == v:
        return 0
    if u > v:
        return -int((a, b, v, u) in SUPPORT)
    return int((a, b, u, v) in SUPPORT)


def normalized_faces():
    # Each of the three positive factors consumes at least one letter, so
    # none can have more than three letters in this bidegree.
    words = ["".join(w) for n in range(4) for w in product("xy", repeat=n)]
    positive = [(a, b) for a in words for b in words if a <= b and 1 <= len(a+b) <= 3]
    sign = [(u, v) for u, v in positive if u < v]
    counts = Counter()
    for (a, b), (c, d), (u, v) in product(positive, positive, sign):
        letters = a+b+c+d+u+v
        if (letters.count("x"), letters.count("y")) != (3, 2):
            continue
        # P(a,b)P(c,d)=P(ac,bd)+P(ad,bc).
        first = ell(a+c, b+d, u, v) + ell(a+d, b+c, u, v)
        # P(c,d)M(u,v)=M(cu,dv)-M(cv,du).
        second = ell(a, b, c+u, d+v) - ell(a, b, c+v, d+u)
        if first != second:
            raise ArithmeticError(("Nonzero boundary pairing", a, b, c, d, u, v))
        counts[first] += 1
    if counts != {0: 122, 1: 9, 2: 2}:
        raise ArithmeticError(("Unexpected table of faces", counts))
    print("Normalized triples in bidegree (3,2):", sum(counts.values()))
    print("Both faces have equal values. Counts by value:", dict(sorted(counts.items())))


def cycle():
    # With C=xy-yx, use [P(1,C)|M(x,y)] - [P(x,C)|M(1,y)]
    #                     + [P(y,C)|M(1,x)].
    for coefficient, a, u, v in ((1, ONE, "x", "y"), (-1, "x", ONE, "y"),
                                  (1, "y", ONE, "x")):
        for epsilon, b in ((1, "xy"), (-1, "yx")):
            yield coefficient*epsilon, a, b, u, v


def variations(word):
    """Insert x^2 at one occurrence of x, counting positions separately."""
    for i, letter in enumerate(word):
        if letter == "x":
            yield word[:i]+"xx"+word[i+1:]


def check_cycle():
    boundary = Counter()
    derivative = 0
    right_product = 0
    for k, a, b, u, v in cycle():
        # Test the product in the full tensor algebra without reduction.
        for l, r, n in ((a+u, b+v, k), (a+v, b+u, -k)):
            boundary[l, r] += n
            boundary[r, l] -= n
        # The infinitesimal substitution acts on all four entries.
        entries = (a, b, u, v)
        for i, word in enumerate(entries):
            for changed in variations(word):
                derivative += k * ell(*entries[:i], changed, *entries[i+1:])
        # Right multiplication by s_x=x tensor 1+1 tensor x in N.
        right_product += k * (ell(a, b, u+"x", v) + ell(a, b, u, v+"x"))
    if any(boundary.values()) or (derivative, right_product) != (-1, -1):
        raise ArithmeticError(("Cycle check failed", boundary, derivative, right_product))
    print("Product of the cycle w: 0")
    print("ell(Dw) =", derivative)
    print("ell(w s_x) =", right_product)


if __name__ == "__main__":
    normalized_faces()
    check_cycle()
