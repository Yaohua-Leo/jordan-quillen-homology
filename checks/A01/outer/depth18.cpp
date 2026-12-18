#define main ordinary_main
#include <coupled.cpp>
#undef main

// Replace the CE bracket temporarily by a two-cochain with formal
// central value. Couple the untouched factors first, the value last.
void virtual_pair(int n,int a,int b,const string& file){
    auto f=vector_in(file);
    B.clear();
    Module last;
    last.n=21;
    last.d=spin(a,b);
    last.cap=1;
    last.ir={{0},{last.d}};
    last.ins[{0,0}]={{0,1}};
    int dest=A.size();
    A.push_back(last);
    total=0;colour=external=0;
    Basis one(1);
    one.id[extend(0,Cell{dest,1,0,0,last.d})]=0;
    total=n;colour=a;external=b;
    int pos=0;
    enumerate(2,[&](const Path& v){
        int h=f.at(pos++);if(!h)return;
        auto& p=B[ab(v.front().a,v.back().a)];
        assert(p.empty());
        p={{dest,1}};
        MapBuilder z(v,one);auto q=z.column();
        assert(q.size()==1&&q[0].first==0&&q[0].second!=0);
        p[0].second=h*inv(q[0].second)%P;
        MapBuilder zz(v,one);auto t=zz.column();
        assert(t.size()==1&&t[0].first==0&&t[0].second==h);
    });
    assert(pos==int(f.size()));
}
void cup(int length,int n1,int a1,int b1,string c1,
         int n2,int a2,int b2,string c2,int d,int e,string out){
    auto left=vector_in(c1);
    virtual_pair(n2,a2,b2,c2);
    int dest=int(A.size())-1;
    total=0;colour=external=0;
    Basis rows(1);
    total=n1;
    vector<int> weights;
    int pos=0;
    each(spin(a2,b2),spin(d,e),[&](int block){
        colour=x(block);external=y(block);
        enumerate(length-2,[&](const Path& v){
            uint64_t z=extend(encode(v),Cell{dest,1,0,block,spin(d,e)});
            auto q=rows.id.emplace(z,int(weights.size()));
            assert(q.second);
            weights.push_back(block==spin(a1,b1)?left.at(pos++):0);
        });
    });
    assert(pos==int(left.size()));
    total=n1+n2;colour=d;external=e;
    vector<int> v;
    enumerate(length,[&](const Path& z){
        MapBuilder col(z,rows);col.mapcol();
        int s=0;
        for(auto [i,y]:col.result)s=red(s+y*weights.at(i));
        v.push_back(red(s*parity(length-2)));
    });
    save_vector(out,v);
    A.pop_back();
}
void project(const string& input,const string& output){
    auto c=vector_in(input);
    int pos=0;
    total=18;colour=0;external=4;
    vector<int> v;
    enumerate(4,[&](const Path& z){
        int t=c.at(pos++);
        if(A[z.back().a].n<=12)v.push_back(t);
    });
    assert(pos==int(c.size()));
    save_vector(output,v);
}
int main(int argc,char**argv){
    assert(argc==4);
    init();load(argv[1]);
    string mode=argv[2];
    if(mode=="project"){project(argv[3],"T12");return 0;}
    ifstream f(argv[3]);assert(f);
    string op;
    while(f>>op){
        if(op=="cup"){
            int len,i,j,k,l,m,n,d,e;string x,y,z;
            f>>len>>i>>j>>k>>x>>l>>m>>n>>y>>d>>e>>z;
            cup(len,i,j,k,x,l,m,n,y,d,e,z);
        }
        else if(op=="d"){
            string name;
            f>>total>>colour>>external>>name;
            Basis r(2);auto M=build(3,r);save(name,M,r.id.size());
        }
        else if(op=="closed"){
            string name;f>>total>>colour>>external>>name;
            auto v=vector_in(name);
            Basis r(3);
            vector<int> out(r.id.size());
            int i=0;
            enumerate(4,[&](const Path& z){
                int a=v.at(i++);if(!a)return;
                MapBuilder b(z,r);b.mapcol();
                for(auto [j,t]:b.result)out.at(j)=red(out[j]+a*t);
            });
            assert(i==int(v.size()));
            for(int t:out)assert(t==0);
            cout<<"Projected class closed in "<<out.size()<<" coordinates."<<endl;
        }
        else if(op=="dual"){
            string name;
            f>>total>>colour>>external>>name;
            auto v=vector_in(name);
            Basis r(4);assert(r.id.size()==v.size());
            int count=0;
            enumerate(5,[&](const Path& z){
                MapBuilder b(z,r);b.mapcol();
                int value=0;
                for(auto [j,k]:b.result)value=red(value+k*v.at(j));
                assert(value==0);++count;
            });
            cout<<"Projection cocycle on "<<count<<" five-chain coordinates."<<endl;
        }
        else abort();
    }
}
