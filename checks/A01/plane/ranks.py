"""Binary adjoint homology. Check dimensions, Euler coefficients and rank records.

No external dependency. With --rebuild, construct the indicated matrices from
binary words and compute the ranks. The inventory check alone is not a rank
calculation. Every bound is a lower bound supplied by an actual minor.
"""
import argparse
from collections import Counter
import csv
from dataclasses import dataclass
import gc
import gzip
import json
from math import comb
import os
from pathlib import Path
import sys
import tempfile

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
BINARY = HERE.parent / "binary"
sys.path.insert(0, str(BINARY))
from dimensions import words


def cutoff(m):
    return max(7, m-8)


def dimensions():
    """Return multiplicities of L(2), indexed by weight, colour and cutoff."""
    T = Counter({(0,0,0,0): 1})
    data = {}
    for n in range(1,20):
        for k in range(n+1):
            a,b = words(k,n-k)
            for t,r in ((-1,a), (0,a+b), (1,a)):
                if not r:
                    continue
                for (w,i,h,j),v in list(T.items()):
                    for q in range(1,min(r,(19-w)//n)+1):
                        T[w+n*q,i+k*q,h+t*q,j+q] += v*comb(r,q)
        for m in range(8,20):
            if n not in (m,cutoff(m)):
                continue
            for i in range((m+1)//2,m+1):
                c = 2*i-m
                d = [T[m,i,1,j]-T[m,i,2,j]-T[m,i+1,1,j]+T[m,i+1,2,j]
                     for j in range(1,14)]
                assert min(d)>=0 and d[12]==0
                if n==m:
                    # Actual adjoint Euler coefficient in the untruncated Lie algebra.
                    assert sum((-1)**j*v for j,v in enumerate(d,1)) == int((m,c)==(19,1))
                data[m,c,n] = d
    return data


def targets(d):
    """The only possible ranks compatible with exactness in degrees 5 through 12."""
    r = {13: 0}
    for j in range(12,4,-1):
        r[j] = d[j-1]-r[j+1]
        assert 0 <= r[j] <= min(d[j-1], d[j-2])
    return r


@dataclass(frozen=True)
class Record:
    weight: int
    colour: int
    degree: int
    target: int
    source: int
    diagonal: int
    rows: int
    columns: int
    minor: int
    determinant: int
    bound: int

    @property
    def key(self):
        return self.weight, self.colour, self.degree

    @property
    def tag(self):
        return "/".join(map(str,self.key))


def expected():
    for m in range(8,20):
        for c in range(m,-1,-2):
            for j in range(5,13):
                yield m,c,j


def records(data):
    with (HERE/"ranks.csv").open(encoding="ascii",newline="") as f:
        table = csv.reader(f)
        assert next(table) == list(Record.__annotations__)
        parsed = [Record(*map(int,row)) for row in table]
    assert [r.key for r in parsed] == list(expected())
    with gzip.open(HERE/"pivots.json.gz","rt",encoding="ascii") as f:
        pivots = json.load(f)
    assert set(pivots) == {r.tag for r in parsed if r.minor}
    for r in parsed:
        m,c,j = r.key
        d = data[m,c,cutoff(m)]
        assert (r.target,r.source)==(d[j-2],d[j-1])
        assert 0<=r.diagonal<=r.bound==targets(d)[j]
        assert r.diagonal+r.minor==r.bound
        assert 0<=r.minor<=min(r.rows,r.columns)
        assert r.rows+r.diagonal<=r.target and r.columns+r.diagonal<=r.source
        assert 1<=r.determinant<=100
        if r.minor:
            I,J = pivots[r.tag]
            assert len(I)==len(J)==len(set(I))==len(set(J))==r.minor
            assert I==sorted(I) and min(I)>=0 and min(J)>=0
            assert max(I)<r.rows and max(J)<r.columns
        else:
            assert (r.rows,r.columns,r.determinant)==(0,0,1)
    print("Checked",len(parsed),"records,",len(pivots),"Schur minors and all full Euler coefficients.")
    print("Weight | shapes | sum of lower bounds in lengths 5 to 12")
    for m in range(8,20):
        totals = [sum(r.bound for r in parsed if r.weight==m and r.degree==j)
                  for j in range(5,13)]
        print(m, m//2+1,*totals)
    return {r.key:r for r in parsed},pivots


def rebuild(options, bykey, pivots):
    """Recompute minors in a clean directory for each chosen highest weight."""
    import numpy as np
    import reduce as rank
    from replay import run, tables
    if sys.byteorder!="little":
        raise SystemExit("Use a little-endian platform.")
    selection = [k for k in expected() if
                 (options.weights is None or k[0] in options.weights) and
                 (options.colours is None or k[1] in options.colours) and
                 (options.degrees is None or k[2] in options.degrees)]
    if not selection:
        raise SystemExit("No colour of that parity and size in the selected weights.")
    root = Path.cwd()
    finished = 0
    with tempfile.TemporaryDirectory(prefix="binary-plane-",dir=root) as tmp:
        work = Path(tmp)
        exe = work/"plane.exe"
        flags = ["-static"] if os.name=="nt" else []
        run(options.compiler,"-std=c++20","-O3","-DPLANE_CE",*flags,
            BINARY/"coupled.cpp","-o",exe)
        tables(9,work/"small")
        tables(11,work/"large")
        for m,c in sorted({k[:2] for k in selection}):
            os.environ["JQ_WEIGHT"]=str(m)
            os.environ["JQ_COLOUR"]=str(c)
            os.environ["JQ_EXTERNAL"]="2"
            tests = [bykey[k] for k in selection if k[:2]==(m,c)]
            with tempfile.TemporaryDirectory(prefix=f"case-{m}-{c}-",dir=work) as directory:
                os.chdir(directory)
                try:
                    if any(r.bound for r in tests):
                        for w in range(3,cutoff(m)):
                            run(exe,work/"small","locals",w,f"local{w}.bin",adaptive=True)
                    for r in reversed(tests):
                        if r.bound:
                            one(r, pivots, options.strict, rank, run, work, exe, np)
                        finished += 1
                        print("Confirmed",r.tag,"bound",r.bound,flush=True)
                        gc.collect()
                finally:
                    os.chdir(root)
    assert finished==len(selection)
    print("Rebuilt all nontrivial bounds in",finished,"selected cases.")


def one(r,pivots,strict,rank,run,work,exe,np):
    m,c,j = r.key
    for t in (j,j-1):
        path = f"level{t}.bin"
        if not Path(path).exists():
            run(exe,work/"large","index",t,path,adaptive=True)
    X = rank.prepare(j,m,plane=True)
    dc,dr,groups,pre,base = X
    assert (len(dr),len(dc))==(r.target,r.source)
    assert base==r.diagonal
    if base==r.bound:
        return
    h,w = int(np.count_nonzero(dr==2)), int(np.count_nonzero(dc==2))
    assert (h,w)==(r.rows,r.columns)
    rank.indexfiles(X)
    run(exe,work/"large","filtered",j,pre,adaptive=True,bound=max(k[0]+1 for k in groups))
    I,J,d = rank.compute(j,X)
    assert len(I)==len(J)==r.minor and base+len(I)==r.bound and d%101
    if strict:
        assert [I.tolist(),J.tolist()]==pivots[r.tag]
        assert int(d)==r.determinant


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild",action="store_true",help="Rebuild all selected CE matrices.")
    parser.add_argument("--strict",action="store_true",help="Also require the recorded pivot order and determinant.")
    parser.add_argument("--weights",type=int,nargs="+",choices=range(8,20))
    parser.add_argument("--colours",type=int,nargs="+",choices=range(20))
    parser.add_argument("--degrees",type=int,nargs="+",choices=range(5,13))
    parser.add_argument("--compiler",default=os.environ.get("CXX","clang++"))
    options = parser.parse_args()
    data = dimensions()
    bykey,pivots = records(data)
    if options.rebuild:
        rebuild(options,bykey,pivots)
    elif options.weights or options.colours or options.degrees or options.strict:
        parser.error("Rank selection and --strict require --rebuild.")
    else:
        print("Record and dimension checks only. Use --rebuild to compute the ranks.")


if __name__=="__main__":
    main()
