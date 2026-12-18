"""Exact check of the matrix-trace kernel in the Q4 pencil.

Python 3.10+, standard library. C01, Theorem 9.1 gives the passage
from this linear algebra to the kernel in degree zero and weight six.
This script does not evaluate the Albert trace.
"""
from collections import Counter
from fractions import Fraction
from itertools import product

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")

# Symmetric word lifts of 2(x1*x4 + x2*x3) and 2*x2*x4 + x3*x3.
RELATIONS = (("14", "41", "23", "32"), ("24", "42", "33"))


def words(n):
    return map("".join, product("1234", repeat=n))


def orbit(t):
    """Circular order up to reflection, representing reversal coinvariants."""
    return min(w[i:] + w[:i] for w in (t, t[::-1]) for i in range(len(t)))


def sign(t):
    if len(set(t)) < 4:
        return 0
    return (-1) ** sum(a > b for i, a in enumerate(t) for b in t[i+1:])


def columns():
    """Return f_R and p_R columns in a common domain basis."""
    for i, relation in enumerate(RELATIONS):
        assert Counter(relation) == Counter(u[::-1] for u in relation)
        for t in words(4):
            if t > t[::-1]:
                continue
            # Use t + reverse(t), including twice a palindrome.
            f = Counter(orbit(u + v) for u in relation for v in (t, t[::-1]))
            p = {("exterior", i): sign(t) + sign(t[::-1])}
            yield f, p


def rank(vectors):
    """Column elimination over Q. Use a fixed total order on the mixed keys."""
    pivots = {}
    for vector in vectors:
        v = {i: Fraction(c) for i, c in vector.items() if c}
        while v:
            i = min(v, key=str)
            a = v[i]
            if i not in pivots:
                pivots[i] = {j: c / a for j, c in v.items()}
                break
            for j, c in pivots[i].items():
                entry = v.get(j, 0) - a * c
                if entry:
                    v[j] = entry
                else:
                    v.pop(j, None)
    return len(pivots)


def main():
    rows = {orbit(w) for w in words(6)}
    cols = list(columns())
    assert (len(rows), len(cols)) == (430, 272)
    assert all(set(f) <= rows for f, p in cols)
    r = rank(f for f, p in cols)
    s = rank({**f, **p} for f, p in cols)
    assert rank(p for f, p in cols) == 2
    assert (r, s) == (234, 234)
    print("f_R has", len(rows), "rows and", len(cols), "columns.")
    print("Ranks over Q for f_R and (f_R,p_R):", r, s)
    print("Dimension of p_R(ker f_R):", s - r)
    # Exterior degree 5 vanishes on four letters, so b_R = 0.
    print("Dimension of the matrix-trace kernel in C01, Theorem 9.1:", 2 - (s - r))
    print("Albert detection is a separate question.")


if __name__ == "__main__":
    main()
