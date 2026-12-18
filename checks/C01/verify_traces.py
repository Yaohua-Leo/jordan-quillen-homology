"""Exact, independent checks for Derived traces of Jordan algebras.

Run with Python 3.10 or later.  No imports outside the standard library.
Default mode verifies the shipped tables, without changing any file.
Use --write to regenerate the three CSV files next to this script.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, gcd
from pathlib import Path
import csv
import io

HERE = Path(__file__).resolve().parent


def check(test, explanation):
    if not test:
        raise AssertionError(explanation)


def sign(word):
    return (-1) ** sum(x > y for x, y in combinations(word, 2))


def lin(*terms):
    """Integer linear combination of sparse dictionaries."""
    ans = {}
    for n, col in terms:
        for i, a in col.items():
            ans[i] = ans.get(i, 0) + n * a
            if not ans[i]:
                del ans[i]
    return ans


def unit(label):
    return {label: 1}


def primitive(col):
    if not col:
        return col
    g = gcd(*col.values())
    if g > 1:
        return {i: a // g for i, a in col.items()}
    return col


def rank(columns):
    """Fraction-free sparse column elimination. Rows need only be hashable."""
    order, pivots = {}, {}
    for col in columns:
        v = {order.setdefault(i, len(order)): a for i, a in col.items() if a}
        while v:
            p = min(v)
            if p not in pivots:
                pivots[p] = primitive(v)
                break
            t = pivots[p]
            a, b = t[p], v[p]
            g = gcd(a, b)
            v = primitive(lin((a // g, v), (-b // g, t)))
    return len(pivots)


def save(name, rows, write):
    out = io.StringIO()
    csv.writer(out, lineterminator="\n").writerows(rows)
    target = HERE / name
    if write:
        target.write_text(out.getvalue(), encoding="utf-8", newline="")
    else:
        check(target.read_text(encoding="utf-8") == out.getvalue(),
              f"Different contents in {name}")


def bracket(a, b):
    # All internal binary vertices are unordered. Signs for two odd generators
    # are carried separately by the external orientation of their two marks.
    return tuple(sorted((a, b), key=repr))


@lru_cache(None)
def trees(labels):
    if len(labels) == 1:
        return (labels[0],)
    return tuple(bracket(l, r)
                 for i in range(len(labels) - 1)
                 for t in combinations(labels[1:], i)
                 for l in trees((labels[0],) + t)
                 for r in trees(tuple(v for v in labels[1:] if v not in t)))


@lru_cache(None)
def expansion(tree):
    if isinstance(tree, int):
        return ((tree,),)
    left, right = map(expansion, tree)
    return tuple(w for a in left for b in right for w in (a+b, b+a))


def relation(triple, p):
    v = Counter()
    for k in triple:
        i, j = [x for x in triple if x != k]
        ij = bracket(i, j)
        v[bracket(ij, bracket(k, p))] += 1
        v[bracket(k, bracket(ij, p))] -= 1
    return dict(v)


def distrel(letters, p):
    return relation([x for x in letters if x != p], p)


def times(letter, col):
    return {bracket(letter, t): v for t, v in col.items()}


def substitutions(letters):
    return [distrel(letters, p) for p in letters]


def free_and_quintic_checks():
    """Use ordinary rooted trees and the four polarizations, without characters."""
    sizes = []
    for n in range(1, 6):
        basis = trees(tuple(range(n)))
        sizes.append((len(basis), rank(Counter(expansion(t)) for t in basis)))
    check(sizes == [(1, 1), (1, 1), (3, 3), (15, 11), (105, 55)], sizes)
    S = tuple(range(5))
    check(rank(substitutions(S[:4])) == 4, "quartic rank")
    pairs = tuple(combinations(S, 2))
    root = {(p, x): times(x, distrel([v for v in S if v != x], p))
            for p, x in permutations(S, 2)}
    inner = {}
    for ab in pairs:
        letters = [bracket(*ab)] + [v for v in S if v not in ab]
        for u in letters:
            inner[ab, u] = distrel(letters, u)
    ranks = [rank(inner.values()), rank([*inner.values(), *root.values()])]
    check(ranks == [40, 50], ranks)
    for p, x in pairs:
        abc = [v for v in S if v not in (p, x)]
        rhs = inner[(p, x), bracket(p, x)]
        for a, b in combinations(abc, 2):
            c, = (v for v in abc if v not in (a, b))
            rhs = lin((1, rhs), (1, inner[(a, b), c]),
                      (-1, inner[(a, b), bracket(a, b)]))
        check(not lin((1, rhs), (-1, root[p, x]), (-1, root[x, p])),
              ("five-leaf identity", p, x))
    print("Rooted trees and special expansion through five letters:", sizes)
    print("Quartic and quintic ranks 4, 40, 50. All ten quintic identities hold.")
    return S, pairs


def zero_product_checks(S, pairs):
    # In weight five the rows of the rooted degree-one complex are magma
    # trees on one e-label and three ordinary labels. The first forty
    # columns below are the Jordan relations in that chain space.
    mark = {ab: 5+i for i, ab in enumerate(pairs)}
    ideals = []
    for ab in pairs:
        letters = [mark[ab]] + [i for i in S if i not in ab]
        ideals.extend(substitutions(letters))
    twice, two_cyclic = [], []
    for ab, cd in combinations(pairs, 2):
        if set(ab) & set(cd):
            continue
        x, = set(S) - set(ab) - set(cd)
        e, g = mark[ab], mark[cd]
        for t in trees(tuple(sorted((x, e, g)))):
            def replace(tree, v, z):
                if isinstance(tree, int):
                    return z if tree == v else tree
                return bracket(*(replace(s, v, z) for s in tree))
            # Orient the exterior marks by ab before cd.
            twice.append(lin((1, unit(replace(t, e, bracket(*ab)))),
                             (-1, unit(replace(t, g, bracket(*cd))))))
        two_cyclic.append({(cd, ab, x): 1, (ab, cd, x): -1})

    singly, one_cyclic = {}, {}
    for p, x in permutations(S, 2):
        abc = [v for v in S if v not in (p, x)]
        row, cyc = Counter(), Counter()
        for ab in combinations(abc, 2):
            c, = [i for i in abc if i not in ab]
            e = mark[ab]
            row[bracket(x, bracket(e, bracket(c, p)))] += 1
            row[bracket(x, bracket(c, bracket(e, p)))] -= 1
            cyc[ab, tuple(sorted((c, p))), x] += 1
            cyc[ab, tuple(sorted((c, x))), p] -= 1
        singly[p, x], one_cyclic[p, x] = row, cyc
    partial = ideals + twice
    sym = [lin((1, singly[i, j]), (1, singly[j, i])) for i, j in pairs]
    rooted = (rank(ideals), rank(partial), rank(partial+sym),
              rank(partial+list(singly.values())))
    cyclic = rank(two_cyclic), rank(two_cyclic+list(one_cyclic.values()))
    check(rooted == (40, 85, 85, 95), ("rooted degree two", rooted))
    check(cyclic == (15, 19), ("pairing degree two", cyclic))
    # In the scalar algebra the distinct f*x and e*e*x monomials are
    # independent. The only possible extra boundaries are the images
    # of the rooted two-cycles. Their f*x projections are injective.
    cycles = len(twice)+len(singly) - (rooted[-1]-rooted[0])
    pair_h = len(two_cyclic)+len(one_cyclic)-cyclic[-1]
    check((cycles, pair_h, pair_h-cycles) == (10, 16, 6), "zero product")
    print("Five-letter rooted ranks", rooted, "and pairing ranks", cyclic)
    print("Five-letter cyclic homology 16, transgression 10, detected image 6.")


@lru_cache(None)
def bracelet(word):
    rev = word[::-1]
    return min(w[j:]+w[:j] for w in (word, rev) for j in range(len(word)))


def principal_checks(write):
    """Diagonals of all positive ranks for 1..7 generators, with repeats."""
    header = ["generators", "rank_of_r", "rank_f", "rank_f_and_p",
              "rank_b", "kernel_dimension", "cokernel_dimension"]
    rows = [header]
    for m in range(1, 8):
        V = tuple(range(m))
        H = [t for t in product(V, repeat=4) if t <= t[::-1]]
        for d in range(1, m+1):
            fc, fp, bc = [], [], []
            for t in H:
                col = Counter(bracelet((i, i)+t) for i in range(d))
                fc.append(col)
                pair = col.copy()
                if len(set(t)) == 4:
                    pair[("wedge", *sorted(t))] = sign(t)
                fp.append(pair)
            for t in combinations(V, 4):
                bc.append({(i, *sorted((i,)+t)): 2*sign((i,)+t)
                           for i in range(d) if i not in t})
            f, plus, b = rank(fc), rank(fp), rank(bc)
            # rank([f;p])-rank(f) is dim p(ker f), the denominator.
            k = comb(m, 4)-b-(plus-f)
            c = m*comb(m, 5)-comb(m, 6)-b
            expected = comb(m-d, 4-d) if 2 <= d <= 4 else 0
            check(k == expected, ("principal", m, d, k, expected))
            check(c >= 0, ("cokernel", m, d))
            rows.append([m, d, f, plus, b, k, c])
    save("principal.csv", rows, write)
    print("Principal relations:", len(rows)-1, "ranks and dimensions verified.")


def components(vertices, edges):
    left, sizes = set(vertices), []
    while left:
        frontier = [left.pop()]
        count = 0
        while frontier:
            a = frontier.pop()
            count += 1
            for b in tuple(left):
                if tuple(sorted((a, b))) in edges:
                    frontier.append(b)
                    left.remove(b)
        sizes.append(count)
    return tuple(sorted(sizes))


def graph_types():
    """Add one vertex, then minimize edge masks over all vertex permutations."""
    types = [frozenset()]
    for n in range(1, 7):
        V = tuple(range(n))
        edges = tuple(combinations(V, 2))
        bit = {edge: 1 << j for j, edge in enumerate(edges)}
        actions = [{(a, b): bit[tuple(sorted((s[a], s[b])))] for a, b in edges}
                   for s in permutations(V)]
        result = {}
        for base in types:
            for mask in range(1 << (n-1)):
                G = base | frozenset((a, n-1) for a in range(n-1) if (mask >> a) & 1)
                key = min(sum(action[e] for e in G) for action in actions)
                if key not in result:
                    result[key] = frozenset(e for e in edges if key & bit[e])
        types = [result[k] for k in sorted(result)]
        check(len(types) == (1, 2, 4, 11, 34, 156)[n-1], ("graph counting", n))
    return types


def graph_checks(write):
    """Compute both quotients directly from all rooted Jordan trees.

    No clique dimensions, orientation map, or information about periods is
    used in the expansion matrices. Compare with the topology only at the end.
    """
    V = tuple(range(6))
    all_edges = set(combinations(V, 2))
    root = 5
    free = []
    for tree in trees(V[:-1]):
        free.append(Counter(bracelet((root,)+w) for w in expansion(tree)))
    free_rank = rank(free)
    target_dim = len({bracelet(w) for w in permutations(V)})
    check((free_rank, target_dim) == (55, 60), "free six-letter dimensions")
    assoc, jord = {}, {}
    for a, b in sorted(all_edges):
        rest = tuple(i for i in V if i not in (a, b))
        def insert(words):
            return Counter(bracelet(edge+w) for edge in ((a, b), (b, a)) for w in words)
        assoc[a, b] = [insert([w]) for w in permutations(rest) if w < w[::-1]]
        jord[a, b] = [insert(expansion(t)) for t in trees(rest)]
        check(rank([*free, *jord[a,b]]) == free_rank, (a, b, "image inclusion"))
        check((rank(jord[a,b]), rank(assoc[a,b])) == (11,12), (a,b))
    rows = [["edges_0_based", "complement_sizes", "clique_b1", "rank_associative",
             "rank_jordan", "rank_sum", "kernel", "cokernel"]]
    hist = Counter()
    for G in graph_types():
        edge_list = sorted(G)
        acols = [col for e in edge_list for col in assoc[e]]
        jcols = [col for e in edge_list for col in jord[e]]
        a, j, total = rank(acols), rank(jcols), rank(acols+free)
        # Dimension of the intersection, modulo the actual Jordan relations.
        k, c = free_rank+a-total-j, target_dim-total
        h = len(components(V, G))-1
        tri = [{(i,j): 1, (j,l): 1, (i,l): -1} for i,j,l in combinations(V, 3)
               if {(i,j), (j,l), (i,l)} <= G]
        first = len(G)-(5-h)-rank(tri)
        comp = components(V, all_edges-G)
        check(k == (0 if comp == (2,4) else first) and c == h,
              ("graph", edge_list, k, c, first, comp))
        rows.append([" ".join(str(i)+str(j) for i,j in edge_list),
                     "+".join(map(str,comp)), first, a, j, total, k, c])
        hist[k] += 1
    save("graphs.csv", rows, write)
    print("Six-vertex isomorphism classes:", len(rows)-1, "kernel histogram:", sorted(hist.items()))
    return rows


@lru_cache(None)
def matchings(vertices, size):
    if size == 0:
        return ((),)
    if len(vertices) < 2*size:
        return ()
    v = vertices[0]
    return matchings(vertices[1:], size) + tuple(
        ((v, b),) + rest for b in vertices[1:]
        for rest in matchings(tuple(i for i in vertices[1:] if i != b), size-1))


def matching_checks(write):
    rows = [["weight", "pairs", "chain_dimension", "rank_of_boundary", "homology_dimension"]]
    for m in range(1, 10):
        V = tuple(range(m))
        dims = [len(matchings(V,i)) for i in range(4)]
        ranks = [rank({e[:j]+e[j+1:]: (-1)**j for j in range(i)}
                      for e in matchings(V,i)) for i in range(4)]
        for q in (1, 2):
            h = dims[q]-ranks[q]-ranks[q+1]
            expected = {(1,3): 2, (1,4): 2, (2,5): 6, (2,6): 16}
            check(h == expected.get((q,m),0), ("matching",q,m,h))
            rows.append([m,q,dims[q],ranks[q],h])
    save("matchings.csv",rows,write)
    print("Matching boundaries in homological degrees 1 and 2 through weight 9 verified.")


def trace_relation_checks():
    # On distinct labels the two blocks at r=n+2 are the sign twist of
    # the coefficient space for the permutation representation on r letters.
    # Ignore the common sign twist for each orbit of the testing projections.
    for r in range(3, 13):
        V = tuple(range(r))
        identity = {(i,i): 1 for i in V}
        projection = [identity]
        for a, b in combinations(V, 2):
            projection.append({(a,b):1,(b,a):1,(a,a):-1,(b,b):-1})
        for a, b, c in combinations(V, 3):
            projection.append({(a,b):1,(b,c):1,(c,a):1,(b,a):-1,(c,b):-1,(a,c):-1})
        check(rank(projection) == 1+(r-1)**2, ("trace projections", r))
    print("Second trace-relation projection ranks for lengths 3 through 12 verified.")


def scalar_projection_checks():
    S = tuple(range(5))
    pairs = tuple(combinations(S,2))
    def diff(p, x):
        col = Counter()
        for a,b in pairs:
            if {p,x} & {a,b}:
                continue
            c, = set(S)-{p,x,a,b}
            col[(a,b), tuple(sorted((c,p))), x] += 1
            col[(a,b), tuple(sorted((c,x))), p] -= 1
        return col
    def project(col):
        out = Counter()
        for (ab,cd,x), v in col.items():
            out[ab] += v
        return {key:value for key,value in out.items() if value}
    d = [diff(*ij) for ij in permutations(S,2)]
    for i,j in pairs:
        check(not lin((1,diff(i,j)),(1,diff(j,i))), "symmetric cancellation")
    check(not any(project(col) for col in d), "scalar projection of f")
    skew = [lin((1,diff(i,j)),(-1,diff(j,i))) for i,j in pairs]
    coeff = [unit(ab) for ab in pairs]
    incidence = [lin((1,coeff[i]),(-1,coeff[j])) for i,j in combinations(range(10),2)
                 if not set(pairs[i]) & set(pairs[j])]
    result = rank(d),rank(skew),rank(incidence)
    check(result == (10,10,9), ("scalar projections", result))
    print("Five-letter scalar projection ranks:", result)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the CSV files")
    args = parser.parse_args()
    trace_relation_checks()
    zero_product_checks(*free_and_quintic_checks())
    scalar_projection_checks()
    matching_checks(args.write)
    principal_checks(args.write)
    graph_checks(args.write)
    print("PASS")


if __name__ == "__main__":
    main()
