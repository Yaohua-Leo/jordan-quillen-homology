"""Reconstruct Appendix C independently in the signed commutative magma.
All ordered substitutions of the arity-four identity and all contexts.
"""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from itertools import product
from functools import cache
from sympy import Matrix,zeros
from characters import determinant
if not __debug__:raise SystemExit('Run without -O')

def add(*terms):
    data=Counter()
    for c,p in terms:
        for t,z in p.items():data[t]+=c*z
    return {x:c for x,c in data.items() if c}

class Magma:
    def __init__(self,W=5):
        self.W=W
        self.basis=defaultdict(list)
        self.grade=[]
        self.name=[]
        self.children=[]
        self.idx={}
        self.gen={}
        for w,d,m,name in [(0,0,1,'m'),(1,0,0,'x'),(2,1,0,'y'),(4,2,0,'z'),(5,3,0,'i')]:
            self.gen[name]=len(self.name)
            self.append(w,d,m,name)
        for w in range(1,W+1):
            for mk in [0,1]:
                for i,j in product(range(len(self.name)),repeat=2):
                    if i>j:continue
                    a,b,c=self.grade[i];e,f,g=self.grade[j]
                    if (a+e,c+g)!=(w,mk) or (i==j and b%2):continue
                    self.idx[i,j]=len(self.name)
                    self.append(w,b+f,mk,'('+self.name[i]+self.name[j]+')',(i,j))
        self.idents=defaultdict(list)
        self.relations=defaultdict(list)
    def append(self,w,d,m,name,children=()):
        self.basis[w,d,m].append(len(self.name))
        self.grade.append((w,d,m));self.name.append(name);self.children.append(children)
    def p(self,x,y):
        out=Counter()
        for a,c in x.items():
            for b,z in y.items():
                v=(a,b) if a<=b else (b,a)
                if v not in self.idx:continue
                sign=(-1)**(self.grade[a][1]*self.grade[b][1]) if a>b else 1
                out[self.idx[v]]+=c*z*sign
        return {i:z for i,z in out.items() if z}
    def polar(self,a,b,c,t):
        l,m,n,o=[self.grade[u][1] for u in (a,b,c,t)]
        def difference(u,v,w):
            h=self.p({u:1},{v:1})
            return add((1,self.p(self.p(h,{t:1}),{w:1})),(-1,self.p(h,self.p({t:1},{w:1}))))
        return add(((-1)**(n*o),difference(a,b,c)),((-1)**(m*(n+o)),difference(a,c,b)),
                   ((-1)**(l*(m+n+o)),difference(b,c,a)))
    def unit(self,name):
        return {self.gen[name]:1}
    @cache
    def deriv(self,i):
        p=self.p
        u=self.unit
        if i in (self.gen['x'],self.gen['m']):return {}
        x,y=u('x'),u('y')
        if i==self.gen['y']:return p(x,x)
        if i==self.gen['z']:return add((1,p(p(x,x),y)),(-1,p(x,p(x,y))))
        if i==self.gen['i']:return add((1,p(x,u('z'))),(Q(1,2),p(y,p(x,y))))
        a,b=self.children[i]
        return add((1,p(self.deriv(a),{b:1})),((-1)**self.grade[a][1],p({a:1},self.deriv(b))))
    def d(self,v):
        return add(*[(z,self.deriv(i)) for i,z in v.items()])
    def four(self,prefix=(),wt=0,mark=0):
        if len(prefix)==4:
            yield prefix
            return
        for i,(w,h,m) in enumerate(self.grade):
            if wt+w>self.W or mark+m>1:continue
            if wt+w+max(0,3-len(prefix)-(1-mark-m))>self.W:continue
            yield from self.four(prefix+(i,),wt+w,mark+m)
    def rows(self,g,rows):
        B=self.basis.get(g,[])
        return Matrix([[x.get(j,0) for j in B] for x in rows]) if rows and B else zeros(len(rows),len(B))
    def setup(self):
        cnt=Counter()
        for args in self.four():
            cnt['substitutions']+=1
            r=self.polar(*args)
            if r:self.idents[self.grade[next(iter(r))]].append(r)
            else:cnt['zero']+=1
        for g in sorted(self.basis,key=lambda g:(g[0],g[2],g[1])):
            w,d,m=g
            self.relations[g].extend(self.idents[g])
            for v in self.relations[g]:
                for j,(a,b,h) in enumerate(self.grade):
                    if w+a>self.W or m+h>1:continue
                    r=self.p(v,{j:1})
                    if r:
                        self.relations[w+a,d+b,m+h].append(r)
                        cnt['contexts']+=1
        return cnt
    def operator(self,word):
        u=self.unit
        x,y=u('x'),u('y')
        ops=dict(t=x,s=self.p(x,x),v=y,r=self.p(x,y),a=u('z'),h=self.p(x,u('z')),j=u('i'))
        q=u('m')
        for i in word[::-1]:q=self.p(ops[i],q)
        return q
    def check(self):
        sizes={}
        for grade,words in self.basis.items():
            w,d,m=grade
            key=w,d-1,m
            M=self.rows(grade,self.relations[grade])
            T=self.rows(key,self.relations.get(key,[]))
            nxt=w,d-2,m
            R=self.rows(nxt,self.relations.get(nxt,[]))
            rank=M.rank()
            V=self.rows(key,[self.deriv(i) for i in words])
            assert T.col_join(M*V).rank()==T.rank()
            assert R.col_join(self.rows(nxt,[self.d(self.deriv(i)) for i in words])).rank()==R.rank()
            sizes[grade]=[len(words),rank,len(words)-rank,T.col_join(V).rank()-T.rank()]
        display={(w,d):x for (w,d,m),x in sorted(sizes.items()) if w>=4 and m==1}
        print("Weight/degree -> raw, relations, dimension, differential rank",display)
        assert list(display.values())==[[9,6,3,0],[9,3,6,3],[2,0,2,2],[20,17,3,0],
              [25,15,10,3],[9,1,8,7],[1,0,1,1]]
        g=(5,1,1)
        names='stv svt sr tttv ttvt ttr tvs tvtt trt vst vttt rs rtt'.split()
        words=self.rows(g,[self.operator(w) for w in names])
        R=self.rows(g,self.relations[g])
        assert R.col_join(words).rank()==R.cols
        K=Matrix([[-1,0,0,0,0,2,1,0,-2,0,0,0,0],[0,-1,0,0,0,0,0,0,2,1,0,0,-2],
                [-2,-1,1,2,-2,0,0,2,2,3,-2,-1,-2]])
        assert K.rank()==3 and R.col_join(K*words).rank()==R.rank()
        T=Matrix([[v.get(w,0) for w in names] for v in [
            dict(ttvt=1,tvtt=-2,vttt=1),dict(ttr=1,trt=-2,rtt=1),dict(tttv=1,ttvt=-2,tvtt=1),
            dict(stv=1,tvs=-1),dict(stv=1,vst=-1),dict(svt=1,vst=-1),
            dict(sr=1,vst=-3,vttt=2),dict(stv=3,tttv=-2,rs=-1)]])
        diff=self.rows(g,[self.d(self.operator(w)) for w in 'at h ta tvv vtv vvt vr rv'.split()])
        assert R.col_join(diff-T*words).rank()==R.rank()
        d=K.col_join(T[[0,1,2,3,4,6,7],:])[:,:10].det()
        assert d==-60
        assert Matrix([[-4,0,-6,0,-5,0,1,1]])*T+Matrix([[10*(int(w=='tttv')-int(w=='ttvt'))
               for w in names]])==K[2,:]-K[1,:]
        print("Weight-five determinant",d,"and the displayed lift of u agree.")

if __name__=='__main__':
    A=Magma()
    counts=A.setup()
    print("Raw trees",len(A.name),"components",len(A.basis),counts)
    assert len(A.name)==107 and len(A.basis)==25
    assert counts=={'substitutions':149,'contexts':57,'zero':6}
    A.check()
