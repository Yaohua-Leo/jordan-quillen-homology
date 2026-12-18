
/* Include the standard coupled CE differential. Only replace the bracket by
   the prescribed two-cochain into a formal central output. */
#define main ordinary_ce_main
#include <coupled.cpp>
#undef main

int main(int argc,char**argv) {
    assert(argc==7);
    init();
    load(argv[1]);
    int n=atoi(argv[2]),d=atoi(argv[3]);
    auto f=vector_in(argv[4]), b=vector_in(argv[5]), y=vector_in(argv[6]);
    B.clear();
    Module sink;
    sink.n=21;                    // only appears as output
    sink.d=spin(d,4);
    sink.cap=1; sink.ir={{0},{sink.d}};
    sink.ins[{0,0}]={{0,1}};
    int dest=A.size(); A.push_back(sink);
    total=0; colour=external=0;
    Basis one(1), four(1);         // dummy row maps, populated below
    one.id[extend(0,Cell{dest,1,0,0,sink.d})]=0;
    total=n;colour=d;external=4;
    int pos=0;
    enumerate(2,[&](const Path& v) {
        int z=f.at(pos++);if(!z)return;
        // A given pair admits at most one coupling to the specified type.
        auto &coef=B[ab(v.front().a,v.back().a)];
        assert(coef.empty());
        coef={{dest,1}};
        MapBuilder t(v,one);auto p=t.column();
        assert(p.size()==1 && p[0].first==0 && p[0].second);
        coef[0].second=z*inv(p[0].second)%P;
        MapBuilder u(v,one); auto q=u.column();
        assert(q.size()==1 && q[0].second==z);
    });
    assert(pos==int(f.size()));
    total=20-n;pos=0;
    enumerate(3,[&](const Path& v){
        auto id=extend(encode(v),Cell{dest,1,0,sink.d,0});
        auto inserted=four.id.emplace(id,pos++);
        assert(inserted.second);
    });
    assert(pos==int(b.size()));
    total=20;colour=external=0;pos=0;
    vector<int> out(b.size());
    enumerate(5,[&](const Path& v){
        int z=y.at(pos++);if(!z)return;
        MapBuilder t(v,four);t.mapcol();
        // The CE rule inserts the new output last, past three remaining slots.
        // Undo that minus sign for the (3,2) unshuffle.
        for(auto [i,m]:t.result)out.at(i)=red(out.at(i)-z*m);
    });
    assert(pos==int(y.size()));
    int val=0;
    for(int i=0;i<int(out.size());i++) val=red(val+out[i]*b[i]);
    cout<<"Two slots "<<f.size()<<", three slots "<<b.size()<<", five slots "<<y.size()<<endl;
    cout<<"Pairing "<<val<<endl;
}
