"""Rational reconstruction for the supplementary two-column verification.
Block names t use the ordinary centroid chart, s the signed chart.
The verifier checks the original rational identities, independently of
these congruences and of the pivots used to obtain them.
"""
from math import isqrt,gcd,lcm,prod
from pathlib import Path
from functools import cache
import sys
import numpy as np
import json

def recover(x,P):
    y=P
    u,v=1,0
    m=isqrt((P-1)//2)
    while x>m:
        t=y//x
        x,y=y-t*x,x
        u,v=v-t*u,u
    if abs(u)>m or gcd(x,u)!=1:return None
    if u<0:x,u=-x,-u
    return x,u
def data(folder,prefix='norm',skip=0):
    files=sorted(Path(folder).glob(prefix+'*.npz'),reverse=True)[skip:]
    P=1
    raw={}
    for f in files:
        p=int(f.stem[len(prefix):])
        a=pow(P,-1,p)
        with np.load(f) as H:
            for k,v in H.items():
                w=raw.get(k,0)
                raw[k]=w+((v.astype(object)-w)%p*a%p)*P
        P*=p
    return raw,P
def reconstruct(V,P,report=True):
    out={}
    for k,x in V.items():
        unique=set(x.flat)-{0}
        rr={a:recover(a,P) for a in unique}
        valid={a:v for a,v in rr.items() if v is not None and max(abs(v[0]),v[1]).bit_length()<P.bit_length()//2-4}
        if report:
            sizes=[max(abs(t[0]),t[1]).bit_length() for t in valid.values()]
            print(k,x.shape,'small',len(valid),'of',len(rr),'bits',max(sizes,default=0))
        if len(valid)!=len(rr):continue
        d=lcm(*(b for _,b in valid.values()))
        vals={a:(b*(d//u)) for a,(b,u) in valid.items()}
        vals[0]=0
        U=np.array([[vals[v] for v in row] for row in x],dtype=object)
        out[k]=(d,U)
    return out

def write(output,values):
    converted={j:[d,v.tolist()] for j,(d,v) in values.items()}
    Path(output).write_text(json.dumps(converted,separators=(',',':'))+'\n',encoding='ascii')

def read(path):
    d=json.loads(Path(path).read_text(encoding='ascii'))
    return {j:(m,np.asarray(v,dtype=object)) for j,(m,v) in d.items()}
def main():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('folder')
    ap.add_argument('--prefix',default='norm')
    ap.add_argument('--skip',default=0,type=int)
    ap.add_argument('--out')
    args=ap.parse_args()
    V,P=data(args.folder,args.prefix,args.skip)
    print('Modulus bits',P.bit_length())
    x=reconstruct(V,P)
    if len(x)==len(V) and x:
        D=lcm(*(d for d,z in x.values()))
        print('All reconstructed, common denominator',D,'bits',D.bit_length())
        if args.out:write(args.out,x)
    elif args.out:raise ValueError('Insufficient reconstruction')
if __name__=='__main__':main()
