/* Include the standard coupled CE differential. Only replace the bracket by
   the prescribed two-cochain into a formal central output. */
#define PLANE_CE
#define main ordinary_ce_main
#include <coupled.cpp>
#undef main

void cap_pair(const string& table,int n,int d,int top,const string& fpath,const string& parent,const string& output) {
    init();
    load(table);
    auto f=vector_in(fpath),y=vector_in(parent);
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
    total=20-n;pos=0;vector<int> subset;
    enumerate(3,[&](const Path& v){
        if(A[v.back().a].n<=top)subset.push_back(pos);
        auto id=extend(encode(v),Cell{dest,1,0,sink.d,0});
        auto inserted=four.id.emplace(id,pos++);
        assert(inserted.second);
    });
    const int count=pos;
    total=20;colour=external=0;pos=0;
    vector<int> out(count);
    enumerate(5,[&](const Path& v){
        int z=y.at(pos++);if(!z)return;
        MapBuilder t(v,four);t.mapcol();
        // The CE rule inserts the new output last, past three remaining slots.
        // Undo that minus sign for the (3,2) unshuffle.
        for(auto [i,m]:t.result)out.at(i)=red(out.at(i)-z*m);
    });
    assert(pos==int(y.size()));

    vector<int> pr;
    for(int i:subset)pr.push_back(out[i]);
    save_vector(output,pr);

    cout<<"Weight "<<n<<" two-slots "<<f.size()<<" full three-slots "<<count<<" projected "<<pr.size()<<" nnz "<<count_if(pr.begin(),pr.end(),[](int z){return z!=0;})<<endl;
}
int main(int argc,char**argv){
    if(argc==9&&string(argv[1])=="cap"){
        cap_pair(argv[2],atoi(argv[3]),atoi(argv[4]),atoi(argv[5]),argv[6],argv[7],argv[8]);return 0;
    }
    // Work with the entire supplied table when constructing the
    // degree-four and degree-five differentials in a chosen quotient.
    if(argc==5&&(string(argv[2])=="filtered"||string(argv[2])=="index")){
        adaptive=true;
        init();
        load(argv[1]);
        if(string(argv[2])=="filtered")restricted(argv[4],atoi(argv[3]));
        else export_paths(WEIGHT,atoi(argv[3]),argv[4]);
        return 0;
    }
    // Directly confirm closure on the projected complement.
    if(argc==4&&string(argv[2])=="closed"){
        init(); load(argv[1]);
        auto v=vector_in(argv[3]);
        Basis two(2); vector<int> z(two.id.size());
        int pos=0;
        enumerate(3,[&](const Path& path){
            int c=v.at(pos++);
            if(!c)return;
            MapBuilder x(path,two);x.mapcol();
            for(auto [i,t]:x.result)z.at(i)=red(z.at(i)+c*t);
        });
        assert(pos==int(v.size()));
        for(int a:z)assert(a==0);
        cout<<"Closed image, checked "<<z.size()<<" coordinates."<<endl;
        return 0;
    }
    return ordinary_ce_main(argc,argv);
}
