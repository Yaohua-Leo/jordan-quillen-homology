"""Independent checks of Sections 157-158. Python 3.10+, standard library.
Run without -O. No files from the author's computational supplement are used.
The alternating functional is checked over Q. A separate presentation matrix
modulo 1009 gives an upper bound on the characteristic-zero quotient dimension.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, product

if not __debug__:
    raise SystemExit("Run without -O: the equality checks use assert")

def key(u):
    return len(u), u

def rep(u):
    return min(u, u[::-1])

def orientations(u):
    return u, u[::-1]

def det(a, b):
    return int(a == "x") - int(b == "x")

@cache
def ab(u):
    def minor(w, idx):
        i, j, k, l = (int(i)-1 for i in idx)
        return det(w[i], w[j])*det(w[k], w[l])
    # The remaining symmetric monomial is determined by the bidegree
    # once the two cross determinants are nonzero.
    return (minor(u, "1235")+minor(u[::-1], "1235")+minor(u, "2534"),
            minor(u, "2436")+minor(u[::-1], "2436")+minor(u, "1643"))

@cache
def W(u, v):
    n = len(u)
    if n+len(v) != 12 or (u+v).count("x") != 6:
        return Q(0)
    if n < 6:
        return -W(v, u)
    if n == 6:
        a, b = ab(u)
        c, d = ab(v)
        g = Q(-1, 2) if u.count("x") == 3 else Q(1)
        return -3*g*(a*d-b*c)
    def D(w):
        return W(w[1:], w[0]+v)+W(w[1:], v+w[0])
    if n % 2:
        return -sum((-1)**i*D(u[i:]+u[:i]) for i in range(n))/2
    a, t = u[0], u[1:]
    if t == t[::-1]:
        return -D(u)/2
    if a == t[-1]:
        s = t[:-1]
        return W(s, a+a+v)+W(s, a+v+a)+W(s, v+a+a)
    return -D(u)-W(t+a, v)

def cyclic(a, b, c):
    return sum(W(s+t, c) for s in orientations(a) for t in orientations(b))

def words(nx, ny):
    for xs in combinations(range(nx+ny), nx):
        yield "".join("x" if i in xs else "y" for i in range(nx+ny))

def check_form():
    pairs, triples = set(), Counter()
    checks = 0
    squares = Counter()
    for w in words(6, 6):
        for i in range(1, 12):
            a, b = w[:i], w[i:]
            checks += 1
            assert W(a, b) == W(a[::-1], b) == W(a, b[::-1]) == -W(b, a)
            if a == rep(a) and b == rep(b) and key(a) <= key(b):
                pairs.add((a, b))
        for i, j in combinations(range(1, 12), 2):
            a, b, c = w[:i], w[i:j], w[j:]
            if (a, b, c) != (rep(a), rep(b), rep(c)) or not key(a) <= key(b) <= key(c):
                continue
            e, f, g = cyclic(a, b, c), cyclic(b, c, a), cyclic(c, a, b)
            triples[i] += 1
            squares[i] += (e-f)**2+(f-g)**2
    diagonal = sum(a == b for a, b in pairs)
    print("Unordered pairs (including diagonal), diagonal, all oriented cuts:",
          len(pairs), diagonal, checks)
    print("Triples by shortest length:", sorted(triples.items()))
    print("Squared discrepancies:", [str(squares[i]) for i in range(1, 5)])
    assert not any(squares.values())
    assert [triples[i] for i in range(1, 5)] == [1666, 790, 402, 46]
    assert W("xxxyxy", "yyyxxy") == -3
    assert W("y", "xyxxyyyxxyx") == -12
    m = "xxyxyy"
    assert 2*W(m+"xxx", "yyy") == 12 and 2*W("xxx", m+"yyy") == 0
    print("Two evaluations:", W("xxxyxy", "yyyxxy"), W("y", "xyxxyyyxxyx"))
    print("Rooted checks:", [str(W("y", z)/6) for z in
          ["xxxyxxyxyyy", "xxxyxxyyxyy", "xxxyxyxyyxy"]])

# Second check. Build the quotient without using W, its recursion, or the
# rewriting rules of Section 158. A cyclic relation is multiplied by four.
def wedge(a, b):
    if a == b:
        return None, 0
    return ((a, b), 1) if key(a) < key(b) else ((b, a), -1)

def relation(a, b, c):
    row = Counter()
    for u, v in product(orientations(a), orientations(b)):
        col, sign = wedge(rep(u+v), c)
        if sign:
            row[col] += sign
    for u, v in product(orientations(b), orientations(c)):
        col, sign = wedge(rep(u+v), a)
        if sign:
            row[col] -= sign
    return row

def reduce_row(row, pivots, prime):
    while row:
        c = max(row)
        if c not in pivots:
            inv = pow(row[c], -1, prime)
            pivots[c] = {j: (z*inv) % prime for j, z in row.items()}
            return
        factor = row[c]
        for j, z in pivots[c].items():
            t = (row.get(j, 0)-factor*z) % prime
            if t:
                row[j] = t
            else:
                row.pop(j, None)

def quotient(nx, ny, prime=1009):
    n = nx+ny
    cols, triples = set(), set()
    for w in words(nx, ny):
        for i in range(1, n):
            a, b = rep(w[:i]), rep(w[i:])
            c, z = wedge(a, b)
            if z:
                cols.add(c)
        for i, j in combinations(range(1, n), 2):
            ts = tuple(sorted((rep(w[:i]), rep(w[i:j]), rep(w[j:])), key=key))
            triples.add(ts)
    ids = {c: j for j, c in enumerate(sorted(cols, key=lambda t:(len(t[0]),t)))}
    pivots = {}
    for a, b, c in sorted(triples, key=lambda t:(len(t[0]),len(t[1]), t)):
        for row in (relation(a, b, c), relation(b, c, a)):
            reduce_row({ids[col]: z % prime for col, z in row.items() if z % prime}, pivots, prime)
    upper = len(cols)-len(pivots)
    print(f"({nx},{ny}) exterior dimension {len(cols)}, rank mod {prime} {len(pivots)}, "
          f"Q-quotient dimension <= {upper}")
    return upper

if __name__ == "__main__":
    check_form()
    for nx, ny in [(4, 4), (5, 4), (5, 5), (6, 5), (7, 5), (6, 6), (7, 6)]:
        assert quotient(nx, ny) == int((nx, ny) == (6, 6))
    print("The central 12th-weight component is exactly a line over Q.")
