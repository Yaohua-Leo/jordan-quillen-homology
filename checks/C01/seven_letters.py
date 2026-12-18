"""Independent rational matrices for the subdivided K_3,3 example.

The program constructs spaces by expansion of all rooted binary trees.
It does not use the representation decomposition or distance argument.
No package beyond verify_traces.py and the Python standard library is used.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import lcm
import verify_traces as vt

S = tuple(range(7))
EDGES = tuple(tuple(map(int, w)) for w in "04 05 06 13 14 15 23 24 25 36".split())
MATCHINGS = tuple((e,f) for e,f in combinations(EDGES, 2) if not set(e) & set(f))


def reverse(w):
    return min(w,w[::-1])


class WordQuotient:
    """Projection to the quotient by all Jordan expansions at a fixed length."""

    def __init__(self, m, cyclic):
        self.reduce_word = vt.bracelet if cyclic else reverse
        self.words = tuple(sorted({self.reduce_word(w) for w in permutations(range(m))}))
        # Integer echelon form for all binary products or all paired trees.
        table = {}
        for t in vt.trees(tuple(range(m-int(cyclic)))):
            tail = (m-1,) if cyclic else ()
            col = Counter(self.reduce_word(w+tail) for w in vt.expansion(t))
            while col:
                p = min(col)
                if p not in table:
                    table[p] = vt.primitive(col)
                    break
                old = table[p]
                col = vt.primitive(vt.lin((old[p],col),(-col[p],old)))
        self.reps = [w for w in self.words if w not in table]
        self.project = {}
        for w in reversed(self.words):
            if w not in table:
                self.project[w] = {w: Fraction(1)}
                continue
            t = table[w]
            out = Counter()
            for u,v in t.items():
                if u == w:
                    continue
                for key,c in self.project[u].items():
                    out[key] -= c*Fraction(v,t[w])
            self.project[w] = {key:c for key,c in out.items() if c}
        # Check every tree, including the redundant generators.
        for t in vt.trees(tuple(range(m-int(cyclic)))):
            tail = (m-1,) if cyclic else ()
            projection = Counter()
            for w in vt.expansion(t):
                projection.update(self.project[self.reduce_word(w+tail)])
            vt.check(not any(projection.values()), ("projection", t))


def expand_marked(e,f,word):
    """Input order is mark e, mark f, then the three sorted vertices.

    Exterior order e before f is external to the associative word.
    Every term of the differential is uniformly scaled by two.
    """
    single = tuple(sorted(set(S)-set(e)-set(f)))
    labels = (e,f)+single
    for j, (vanish,survive) in enumerate(((e,f),(f,e))):
        index = word.index(j)
        tail = tuple(sorted(set(S)-set(survive)))
        new_order = (survive,)+tail
        prefix = tuple(labels[x] for x in word[:index])
        suffix = tuple(labels[x] for x in word[index+1:])
        for pair in (vanish,vanish[::-1]):
            yield survive, tuple(new_order.index(x) for x in prefix+pair+suffix), (-1)**j


def matrices(source,target):
    projected, stacked = [], []
    for i, (e,f) in enumerate(MATCHINGS):
        for word in source.reps:
            terms = Counter()
            for edge,w,c in expand_marked(e,f,word):
                for key,v in target.project[target.reduce_word(w)].items():
                    terms[edge,key] += c*v
            denom = lcm(*(c.denominator for c in terms.values()))
            col = {k:int(c*denom) for k,c in terms.items() if c}
            projected.append(col)
            stacked.append({**col, ("cyclic", i):denom*vt.sign(word)})
    return projected,stacked


def witness():
    special = (3,6)
    zero = {((0,4),special), ((0,5),special), ((0,6),(1,3)), ((0,6),(2,3))}
    return [0 if t in zero else (-1 if special in t else 1) for t in MATCHINGS]


def run(write):
    vt.check(len(MATCHINGS)==26, "matching count")
    qr5,qr6 = WordQuotient(5,False),WordQuotient(6,False)
    qc5,qc6 = WordQuotient(5,True),WordQuotient(6,True)
    dims = tuple(len(q.reps) for q in (qr5,qr6,qc5,qc6))
    vt.check(dims == (5,30,1,5), ("missing dimensions", dims))
    print("Missing spaces in lengths 5 and 6, rooted then cyclic:",dims)
    rr,rs = matrices(qr5,qr6)
    cr,cs = matrices(qc5,qc6)
    ranks = tuple(vt.rank(a) for a in (rr,rs,cr,cs))
    vt.check(ranks == (114,114,25,26), ("four comparison ranks",ranks))
    print("Rooted differential and stacked map, cyclic differential and stacked map:",ranks)

    # Use an explicit lift on the increasing word, independently of the basis
    # selected in the quotient elimination. Test d(lift) against all trees.
    projected, full = Counter(), Counter()
    z = witness()
    for (e,f),a in zip(MATCHINGS,z):
        for edge,w,c in expand_marked(e,f,tuple(range(5))):
            h = vt.bracelet(w)
            full[edge,h] += a*c
            for key,b in qc6.project[h].items():
                projected[edge,key] += a*c*b
    vt.check(not any(projected.values()), "cyclic formula does not close")
    vt.check(any(full.values()), "lift is already closed")
    print("The explicit lift has",sum(bool(x) for x in full.values()),
          "nonzero bracelet coordinates after unnormalized expansion.")
    rows = [["first_pair","second_pair","coefficient","remaining_labels"]]
    for (e,f),x in zip(MATCHINGS,z):
        labels = sorted(set(S)-set(e)-set(f))
        rows.append(["".join(map(str,e)),"".join(map(str,f)),x,"".join(map(str,labels))])
    vt.save("seven-letter-cycle.csv",rows,write)
    print("PASS")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write seven-letter-cycle.csv")
    run(parser.parse_args().write)
