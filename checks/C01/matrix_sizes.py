"""Exact six-letter trace ranks for the two finite sizes in the paper.

Use python -B matrix_sizes.py to verify the shipped table.
The script imports only verify_traces.py and the standard library.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import csv
import verify_traces as vt


V = tuple(range(6))
GROUP = tuple(permutations(V))


def rev(p):
    return tuple(p.index(i) for i in V)


# A trace monomial and the simultaneous reversal of its cycles have the
# same image under the even projector. In characteristic zero one may
# therefore work in coinvariants under inversion.
ORBITS = sorted({min(p, rev(p)) for p in GROUP})
INDEX = {p: i for i, q in enumerate(ORBITS) for p in (q,rev(q))}


def cycle(w):
    p = list(V)
    for i,j in zip(w,w[1:]+w[:1]):
        p[i] = j
    return tuple(p)


def alternating_relations(n):
    """All translates of the antisymmetrizer on n+1 positions.

    Keep 5-n arrows of a permutation fixed and alternate the rest.
    """
    for leave in combinations(V,5-n):
        domain = tuple(i for i in V if i not in leave)
        for target in permutations(V,len(leave)):
            col = Counter()
            possible = tuple(j for j in V if j not in target)
            for u in permutations(possible):
                p = [0]*6
                for a,b in zip(leave+domain, target+u):
                    p[a] = b
                col[INDEX[tuple(p)]] += vt.sign(u)
            yield {k:x for k,x in col.items() if x}


def relation_pairs(i,j):
    """Insert ij+ji at the letter i in a multitrace on the other five slots."""
    remaining = tuple(v for v in V if v != j)
    pairs = set()
    for image in permutations(remaining):
        p = dict(zip(remaining,image))
        p[j],p[i] = p[i],j
        ij = tuple(p[a] for a in V)
        swap = {i:j,j:i}
        ji = tuple(swap.get(p[swap.get(a,a)],p[swap.get(a,a)]) for a in V)
        pairs.add(tuple(sorted((INDEX[ij],INDEX[ji]))))
    return sorted(pairs)


def product_quotient(graph,pairs):
    # The relation columns before trace identities are sums of two basis
    # vectors. Each component of this graph is a signed line or is zero.
    adjacency = [[] for _ in ORBITS]
    for e in graph:
        for a,b in pairs[e]:
            adjacency[a].append(b)
            adjacency[b].append(a)
    reduction = {}
    for start in range(len(ORBITS)):
        if start in reduction:
            continue
        todo, sides = [start], {start:1}
        odd_cycle = False
        while todo:
            vertex = todo.pop()
            for neighbour in adjacency[vertex]:
                if neighbour not in sides:
                    sides[neighbour] = -sides[vertex]
                    todo.append(neighbour)
                elif sides[neighbour] == sides[vertex]:
                    odd_cycle = True
        for v,s in sides.items():
            reduction[v] = (start,0 if odd_cycle else s)

    def project(col):
        out = Counter()
        for k,a in col.items():
            j, s = reduction[k]
            if s:
                out[j] += s*a
        return {k:x for k,x in out.items() if x}
    return project


def rank_pair(relations, extra):
    """One elimination for rank(K) and rank(K plus the pairing columns)."""
    pivots = {}
    def insert(v):
        while v:
            k = min(v)
            if k not in pivots:
                pivots[k] = vt.primitive(v)
                return
            r = pivots[k]
            a, b = r[k], v[k]
            g = vt.gcd(a,b)
            v = vt.primitive(vt.lin((a//g, v),(-b//g, r)))
    for col in relations:
        insert(col)
    r = len(pivots)
    for col in extra:
        insert(col)
    return r,len(pivots)


def run(write):
    graph_table = list(csv.DictReader((Path(__file__).resolve().parent/"graphs.csv")
                                      .read_text(encoding="utf-8").splitlines()))
    vt.check(len(ORBITS) == 398 and len(graph_table) == 156, "input size")
    pairs = {e:relation_pairs(*e) for e in combinations(V,2)}
    alt = {n:list(alternating_relations(n)) for n in (2,3)}
    free = [Counter(INDEX[cycle((5,)+w)] for w in vt.expansion(t))
            for t in vt.trees(V[:-1])]
    vt.check(vt.rank(free) == 55, "free Jordan image")
    rows = [["edges_0_based","rank_2","augmented_rank_2","image_2",
             "rank_3","augmented_rank_3","image_3","stable_image"]]
    drops = Counter()
    for number, record in enumerate(graph_table):
        graph = [tuple(map(int,edge)) for edge in record["edges_0_based"].split()]
        proj = product_quotient(graph,pairs)
        extra = [proj(row) for row in free]
        stable = 55-int(record["rank_jordan"])-int(record["kernel"])
        vt.check(vt.rank(extra) == stable, ("trace quotient", graph))
        line = [record["edges_0_based"]]
        for n in (2,3):
            base,total = rank_pair((proj(a) for a in alt[n]),extra)
            dim = total-base
            line.extend([base,total,dim])
            if n==3:
                vt.check(dim == stable, ("size three",graph,dim,stable))
            else:
                vt.check(dim <= stable, ("size two",graph))
                drops[stable-dim] += 1
        rows.append(line+[stable])
        if (number+1) % 25 == 0:
            print("checked", number+1, "graphs",flush=True)
    vt.check((rows[1][3],rows[1][6]) == (45,55), "free finite example")
    vt.save("matrix-sizes.csv",rows,write)
    print("Size-three ranks agree with all 156 stable images.")
    print("Size-two deficits:",sorted(drops.items()))
    print("PASS")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write matrix-sizes.csv")
    run(parser.parse_args().write)
