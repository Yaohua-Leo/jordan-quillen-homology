"""Small rational rank certificates for the instance with seven distinct labels.

The input top-functional.csv is an integer functional, verified by taking
dot products on all the rooted trees. It is not used in upper bounds.
Only Python 3.10+, verify_traces.py and seven_letters.py are needed.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import permutations, combinations
from math import lcm
import csv
import verify_traces as vt
import seven_letters as sev

S = sev.S
G = frozenset(sev.EDGES)
ORDER = (0,3,4,5,6,1,2)
TO_CIRCLE = {v:i for i,v in enumerate(ORDER)}
H = frozenset(e for e in combinations(S,2) if (TO_CIRCLE[e[1]]-TO_CIRCLE[e[0]]) % 7 not in (1,6))
ALL = frozenset(combinations(S,2))


def subsets(t):
    for r in range(len(t)+1):
        for u in combinations(sorted(t),r):
            yield frozenset(u)


def edge_text(E):
    return " ".join(f"{i}{j}" for i,j in sorted(E))


def edges(text):
    return frozenset(tuple(map(int,s)) for s in text.split())


def basic_cases():
    # Triangle plus quadrilateral, the three subdivisions of K5,
    # and the five minimal forbidden edge additions up to relabelling.
    yield "3+4", edges("01 12 02 34 45 56 36")
    complete = frozenset(combinations(range(5),2))
    yield "one_twice", (complete-edges("01"))|edges("05 56 16")
    yield "incident", (complete-edges("01 02"))|edges("05 15 06 26")
    yield "disjoint", (complete-edges("01 23"))|edges("05 15 26 36")
    for add in ("03","12","16 26","16 01","01 02"):
        yield "forbid_"+add.replace(" ","_"), G | edges(add)


def integer(col):
    den = lcm(*(x.denominator for x in col.values()))
    return {i:int(den*x) for i,x in col.items() if x}


def upper_bounds(write):
    qr5,qr6 = sev.WordQuotient(5,False),sev.WordQuotient(6,False)
    qc5,qc6 = sev.WordQuotient(5,True),sev.WordQuotient(6,True)

    @lru_cache(None)
    def two_marked(e,f,cyclic):
        source,target = (qc5,qc6) if cyclic else (qr5,qr6)
        columns = []
        for w in source.reps:
            col = Counter()
            for h,t,c in sev.expand_marked(e,f,w):
                for i,v in target.project[target.reduce_word(t)].items():
                    col[(h,i)] += c*v
            if not cyclic:
                col[("proj",e,f)] = vt.sign(w)
            columns.append(integer(col))
        return columns

    @lru_cache(None)
    def triangle(tri, unrestricted=False):
        # Bracket sum on a triangle is a degree-one associative cycle b.
        # Take differences of adjacent cyclic cuts of the five-slot word
        # containing b. Their cyclic images vanish, including after reversal.
        others = tuple(x for x in S if x not in tri)
        cols = []
        for rest in permutations(others):
            if rest > rest[::-1]:
                continue
            first = (9,)+rest
            for r in range(0 if unrestricted else 1,5):
                col = Counter()
                context = ((first[r:]+first[:r],1),) if unrestricted else (
                           (first,1),(first[r:]+first[:r],-1))
                for u,s in context:
                    at = u.index(9)
                    for e in combinations(tri,2):
                        j, = set(tri)-set(e)
                        basis = (9,)+tuple(x for x in S if x not in e)
                        for pair,sgn in (((9,j),1),((j,9),-1)):
                            t = tuple(basis.index(x) for x in u[:at]+pair+u[at+1:])
                            for i,v in qr6.project[qr6.reduce_word(t)].items():
                                col[e,i] += s*sgn*v
                cols.append(integer(col))
        return cols

    def data(E):
        mm = [(e,f) for e,f in combinations(sorted(E),2) if not set(e)&set(f)]
        cyclic = [col for e,f in mm for col in two_marked(e,f,True)]
        stacked = [col for e,f in mm for col in two_marked(e,f,False)]
        for t in combinations(S,3):
            if set(combinations(t,2)) <= E:
                stacked.extend(triangle(t))
        plain = [{k:v for k,v in row.items() if k[0]!="proj"} for row in stacked]
        # Put the common rows first in the tableau to keep the integer
        # eliminations sparse. The final rank is independent of pivot order.
        r,rs,rc = vt.rank(plain),vt.rank(stacked),vt.rank(cyclic)
        return len(mm),rc,r,rs,len(mm)-rc-(rs-r)

    rows = [["case","edges_0_based","matchings","cyclic_rank","root_rank","stacked_rank","upper"]]
    for name,E in basic_cases():
        a = data(E)
        vt.check(a[-1]==0, (name,a))
        rows.append([name,edge_text(E),*a])
        print(name,a,flush=True)
    vt.check(H-G == edges("01 26 35 46"),"Hamiltonian complement")
    for extra in subsets(H-G):
        a = data(G|extra)
        vt.check(a[-1]==1, (edge_text(extra),a))
        name = "inside_" + edge_text(extra).replace(" ","_")
        rows.append([name,edge_text(G|extra),*a])
        print(name,a,flush=True)
    vt.save("seven-upper.csv",rows,write)

    # The graph one step below the top. Allow all contexts of a triangle
    # braid, not only those that vanish in cyclic words. Keep exactly the
    # cyclic output coordinate at the matching 06,14.
    intermediate = G | edges("01 26 35")
    chosen = ("proj",(0,6),(1,4))
    base,aug = [],[]
    for e,f in combinations(sorted(intermediate),2):
        if set(e)&set(f):
            continue
        for col in two_marked(e,f,False):
            u = {k:x for k,x in col.items() if k[0]!="proj"}
            base.append(u)
            aug.append(col if (e,f)==chosen[1:] else u)
    for t in combinations(S,3):
        if set(combinations(t,2))<=intermediate:
            col = triangle(t,True)
            base.extend(col)
            aug.extend(col)
    # The unrestricted contexts are open words with the formal triangle
    # slot in any of the five positions, modulo signed word reversal.
    r = vt.rank(base),vt.rank(aug)
    vt.check(r==(207,207),("single edge projection",r))
    print("One-edge specialization ranks:",r)


def lower_bound():
    # All coordinates below are circle labels, from 0 through 6 in the
    # order specified by ORDER. A single compressed mark is denoted by 9.
    entries = {}
    with (vt.HERE/"top-functional.csv").open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            part = row["part"]
            d = int(row["cyclic_edge_distance"] or 0)
            w = tuple(map(int,row["normalized_word"]))
            key = part,d,w
            vt.check(key not in entries, ("duplicate",key))
            entries[key] = int(row["value"])
    vt.check(len(entries)==172, "functional support")
    visited = set()

    def value(key,reflected):
        if key==reflected:
            return 0
        rep = min(key,reflected)
        visited.add(rep)
        return (1 if key==rep else -1)*entries.get(rep,0)

    def representative(w):
        return min(tuple((i-u[0])%7 for i in u) for u in (w,w[::-1]))

    @lru_cache(None)
    def rooted(w):
        k = representative(w)
        other = representative(tuple((-i)%7 for i in w))
        return value(("r",0,k),("r",0,other))

    @lru_cache(None)
    def cyclic(edge,word):
        i,j = edge
        if (j-i)%7 > 3:
            i,j = j,i
        d = (j-i)%7
        vt.check(d in (2,3), "circle edge")
        w = tuple((v-i)%7 if v!=9 else 9 for v in word)
        other = tuple((d-v)%7 if v!=9 else 9 for v in w)
        return value(("c",d,vt.bracelet(w)),("c",d,vt.bracelet(other)))

    # Check all 14 edges directly, even though translations reduce to two.
    @lru_cache(None)
    def total(e,w):
        i = w.index(9)
        out = cyclic(e,w)
        for pair in (e,e[::-1]):
            out += rooted(w[:i]+pair+w[i+1:])
        return out

    count = 0
    for e in combinations(S,2):
        if (e[1]-e[0])%7 in (1,6):
            continue
        rest = tuple(v for v in S if v not in e)+(9,)
        for tree in vt.trees(rest):
            vt.check(sum(total(e,w) for w in vt.expansion(tree))==0,
                     ("functional on a Jordan expansion",e,tree))
            count += 1
    vt.check(count==14*945 and set(entries)<=visited, "functional scope")

    pairing = 0
    for (e,f),a in zip(sev.MATCHINGS,sev.witness()):
        for h,t,c in sev.expand_marked(e,f,tuple(range(5))):
            actual = (9,)+tuple(TO_CIRCLE[x] for x in S if x not in h)
            edge = tuple(TO_CIRCLE[x] for x in h)
            pairing += a*c*cyclic(edge,tuple(actual[i] for i in t))
    vt.check(pairing==-21, ("pairing with the class",pairing))
    print("Lower certificate:",count,"zero tests; value on twice the cycle:",pairing)


def types_inside():
    def signature(E):
        return min(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in E))
                   for p in permutations(S))
    types = {}
    for extra in subsets(H-G):
        key = signature(G|extra)
        types.setdefault(key,[]).append(edge_text(extra))
    entries = [(values[0],len(values)) for values in types.values()]
    vt.check(entries == [("",1),("01",2),("26",2),("01 26",2),
                         ("01 35",1),("01 46",3),("01 26 35",4),
                         ("01 26 35 46",1)], ("unlabelled types", entries))
    print("Eight isomorphism types in the indicated interval.")


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="regenerate seven-upper.csv")
    args = parser.parse_args()
    lower_bound()
    types_inside()
    upper_bounds(args.write)
    print("PASS")
