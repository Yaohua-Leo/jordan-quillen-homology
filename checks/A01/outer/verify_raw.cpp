/*
 * Verification in the ordinary exterior basis on the two-generator
 * Jordan plane. No coupled basis, reduced differential or rank data.
 *
 * A word is 1 followed by the bits of its letters (x = 0, y = 1).
 * We use e, -h/2, -f and the identity matrix. The bracket is four
 * times the matrix commutator. This scale changes no kernel or image.
 */
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using u32 = uint32_t;
using i64 = int64_t;
using wide = __int128_t;
using Row = array<i64,5>;
using Entry = array<i64,2>;
using WordKey = array<u32,3>;
constexpr int total = 18;
constexpr int mark = 1<<total;
constexpr int N = 1<<18;        // d3 can have a 17-letter output beside one letter
constexpr int NC = 48620;       // binomial(18,9)
constexpr int triples = 1269971;
constexpr int vectors = 6166;

void require(bool ok, const string& message) {
    if (!ok) throw runtime_error(message);
}
string digits(wide a) {
    if (a < 0) return "-" + digits(-a);
    if (a < 10) return string(1,char('0'+int(a)));
    return digits(a/10)+digits(a%10);
}
int len(u32 a) {return int(bit_width(a))-1;}
int ones(u32 w) {return int(popcount(w))-1;}
u32 join(u32 a,u32 b) {
    const auto n=len(b);
    return (a<<n)+(b^(1u<<n));
}
u32 part(u32 w,int start,int n) {
    auto s=1u<<n;
    return s|((w>>(total-start-n))&(s-1));
}
u32 backwards(u32 w) {
    u32 y=1;
    while(w>1){y=(y<<1)+(w&1);w>>=1;}
    return y;
}
u32 necklace(u32 w) {
    u32 a=w;
    const auto n=len(w);
    const u32 L=1u<<n;
    for(int i=1;i<n;++i){
        w=L|((w<<1)&(L-1))|((w>>(n-1))&1);
        a=min(a,w);
    }
    return a;
}

enum Kind {E,H,F,S};
struct Atom {u32 w;Kind k;};
struct Mono {u32 w;int c;};
struct Column {
    array<Mono,4> terms;
    int n=0;
    void add(u32 w,int c){terms[n++]={w,c};}
    const Mono* begin()const{return terms.data();}
    const Mono* end()const{return terms.data()+n;}
};
Column basis[2][N];
int byContent[mark];
const Column& expansion(Atom a) {return basis[a.k==S][a.w];}
bool allowed(Atom a) {return a.w<N && expansion(a).n!=0;}
void dictionaries() {
    for(u32 a=2;a<N;++a){
        const auto b=backwards(a);
        if(a<=b){
            basis[0][a].add(a,1);
            if(a!=b)basis[0][a].add(b,1);
        }
        const auto c=necklace(a),d=necklace(b);
        // In a cyclic orbit stable under reversal use simple differences.
        // Otherwise subtract the fixed pivot difference of the earlier orbit.
        if((c==d&&a<b)||(c<d&&a!=c)){
            basis[1][a].add(a,1);
            basis[1][a].add(b,-1);
            if(c!=d){
                basis[1][a].add(c,-1);
                basis[1][a].add(backwards(c),1);
            }
        }
    }
    int q=0;
    for(u32 w=0;w<mark;++w)byContent[w]=(popcount(w)==9?q++:-1);
    require(q==NC,"content enumeration");
}

// Coefficients of (2 A)(2 B) on e, -h/2, -f, I_2 in this order.
using Matrix = array<array<int,2>,2>;
const Matrix matrices[4]={
    {{{0,2},{0,0}}}, {{{-1,0},{0,1}}},
    {{{0,0},{-2,0}}}, {{{2,0},{0,2}}}
};
struct Contribution{Kind k;int c;};
vector<Contribution> mult[4][4];
void matrix_products(){
    for(int a=0;a<4;++a)for(int b=0;b<4;++b){
        Matrix z{};
        for(int i=0;i<2;++i)for(int j=0;j<2;++j)
          for(int k=0;k<2;++k)z[i][j]+=matrices[a][i][k]*matrices[b][k][j];
        require((z[0][0]+z[1][1])%2==0,"trace parity");
        const int d[4]={z[0][1],z[1][1]-z[0][0],-z[1][0],(z[0][0]+z[1][1])/2};
        for(int k=0;k<4;++k)if(d[k])mult[a][b].push_back({Kind(k),d[k]});
        for(int i=0;i<2;++i)for(int j=0;j<2;++j){
            int r=0;
            for(int k=0;k<4;++k)r+=d[k]*matrices[k][i][j];
            require(r==2*z[i][j],"matrix expansion");
        }
    }
}
// In every basis vector its pivot word occurs once with coefficient
// one and never in a different basis vector of that type. Consequently
// the coordinates of a Lie element are just its pivot coefficients.
template<class G> inline void product(Atom a,Atom b,int factor,G&& visit){
    for(auto h:mult[a.k][b.k]){
        for(Mono x:expansion(a))for(Mono y:expansion(b)){
            Atom z{join(x.w,y.w),h.k};
            if(allowed(z))visit(z,factor*h.c*x.c*y.c);
        }
    }
}
template<class G> inline void bracket(Atom a,Atom b,int sign,G&& visit){
    product(a,b,sign,visit);
    product(b,a,-sign,visit);
}

struct Forms {
    // Sorting the two cuts into a 136-element index avoids dense storage
    // for the much larger cube of absolute word labels.
    vector<Entry> a;
    vector<int> slot;
    Forms():slot(2*136*NC,-1){}
    int index(u32 x,u32 y,u32 z,bool scalar)const{
        int i=len(x),j=i+len(y);
        const int rank=byContent[join(join(x,y),z)-mark];
        if(rank<0)throw runtime_error("unexpected content");
        return (2*((j-1)*(j-2)/2+i-1)+scalar)*NC+rank;
    }
    void insert(const WordKey& w,const Entry& val){
        const auto k=index(w[0],w[1],w[2]%mark,w[2]>=mark);
        require(slot[k]==-1,"duplicate triple");
        slot[k]=int(a.size());
        a.push_back(val);
    }
    inline void add(Entry& out,Atom x,Atom y,Atom z,int c)const{
        // Place the weight-zero slot last. The other two slots are raising.
        if(x.k!=E){swap(x,z);swap(x,y);}
        else if(y.k!=E){swap(y,z);c=-c;}
        if(x.k!=E||y.k!=E||(z.k!=H&&z.k!=S))throw runtime_error("Cartan weight");
        if(x.w==y.w)return;
        if(x.w>y.w){swap(x,y);c=-c;}
        if(max({x.w,y.w,z.w})>=65536)return; // pullback from cutoff 15
        const int t=slot[index(x.w,y.w,z.w,z.k==S)];
        if(t<0)throw runtime_error("missing input triple");
        for(int k=0;k<2;k++)out[k]+=c*a[t][k];
    }
};
void checkzero(Entry x,const char* title){
    if(x[0]||x[1])throw runtime_error(string(title)+" failed: "+
                                   to_string(x[0])+" "+to_string(x[1]));
}
template<class Fcn>
void readfile(const char* path,int count,int limit,i64 bound,Fcn&& f){
    ifstream h(path,ios::binary);
    require(h.good(),"open raw input");
    WordKey prev{};
    for(int j=0;j<count;++j){
        Row row;
        h.read(reinterpret_cast<char*>(row.data()),sizeof(row));
        require(h.good(),"truncated raw input");
        require(row[0]>=2&&row[0]<row[1]&&row[1]<(2<<limit)&&
                row[2]>=2&&row[2]<mark+(2<<limit),"word bounds");
        WordKey w{u32(row[0]),u32(row[1]),u32(row[2])};
        require(prev<w,"keys not strictly increasing");
        prev=w;
        u32 z=w[2]%mark;
        require(z>=2&&z<(2u<<limit),"weight-zero pivot bounds");
        require(allowed({w[0],E})&&allowed({w[1],E})&&
                allowed({z,w[2]>=mark?S:H}),"word is not a pivot");
        require(len(w[0])+len(w[1])+len(z)==18&&
                ones(w[0])+ones(w[1])+ones(z)==9,"bidegree");
        require(row[3]>=-bound&&row[3]<=bound&&row[4]>=-bound&&row[4]<=bound,
                "coefficient out of range");
        f(w,Entry{row[3],row[4]});
    }
    require(h.peek()==EOF,"raw input contains extra rows");
}

// Raw input bounds are 10^12 for a cochain and 1024 for a chain.
// Each bracket is a sum of at most 2*4*4*4 terms of magnitude ≤8.
// Thus every local four-chain contraction is below 6*128*8*10^12.
// A two-chain boundary coefficient is bounded by 6166*3*128*8*1024.
// Use signed 128-bit integers for scalar pairings and the determinant.
void cycle_check(const char* data,const Forms& omega){
    unordered_map<uint64_t,Entry> boundary;
    wide q[2][2]={};
    auto term=[&](const WordKey& w,Entry u){
        const Atom a[3]={{w[0],E},{w[1],E},{w[2]%mark,w[2]>=mark?S:H}};
        Entry value{};
        omega.add(value,a[0],a[1],a[2],1);
        for(int i=0;i<2;i++)for(int j=0;j<2;j++)
            q[i][j]+=wide(value[i])*u[j];
        for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
            const auto b=a[3-i-j];
            bracket(a[i],a[j],(i+j)%2?1:-1,[&](Atom r,int z){
                if(r.k!=E||b.k!=E)throw runtime_error("cycle image type");
                if(r.w==b.w)return;
                auto key=(uint64_t(min(r.w,b.w))<<32)|max(r.w,b.w);
                auto& v=boundary[key];
                z*=(r.w<b.w?1:-1);
                for(int k=0;k<2;k++)v[k]+=u[k]*z;
            });
        }
    };
    readfile(data,vectors,16,1024,term);
    for(auto& [key,v]:boundary)checkzero(v,"cycle boundary");
    cout<<"Both d3 equations vanish in the full algebra, with "
        <<boundary.size()<<" pairs touched.\n";
    cout<<"Pairing, cochains by cycles\n";
    for(auto& line:q)cout<<digits(line[0])<<" "<<digits(line[1])<<"\n";
    const auto det=q[0][0]*q[1][1]-q[0][1]*q[1][0];
    cout<<"Determinant "<<digits(det)<<endl;
    require(det!=0,"singular pairing");
}

// Verify all colour-lowering images, including scalar-word expansions,
// on the full (10,8) space. The trivial tail need not be assumed.
void lowering(const Forms& omega){
    int colour=0,ext=0,full=0,shorter=0;
    for(u32 n=0;n<mark;n++){
        int p=popcount(n);
        if(p!=8&&p!=9)continue;
        for(int i=1;i<17;i++)for(int j=i+1;j<18;j++){
            u32 x=part(n,0,i),y=part(n,i,j-i),z=part(n,j,18-j);
            if(x>=y||!allowed({x,E})||!allowed({y,E}))continue;
            if(p==9 && y<z && allowed({z,E})){
                // [f,e]=-h. The factor two is retained.
                Entry value{};
                omega.add(value,{x,H},{y,E},{z,E},2);
                omega.add(value,{x,E},{y,H},{z,E},2);
                omega.add(value,{x,E},{y,E},{z,H},2);
                checkzero(value,"external lowering");
                ext++;
            }
            for(auto t:{H,S}){
                Atom a[3]={{x,E},{y,E},{z,t}};
                if(!allowed(a[2]))continue;
                if(p==9){
                    full++;
                    if(max({x,y,z})<65536){
                        shorter++;
                        if(omega.slot[omega.index(x,y,z,t==S)]<0)
                            throw runtime_error("raw coordinate omitted");
                    }
                    continue;
                }
                Entry value{};
                for(int slot=0;slot<3;slot++){
                    const auto orig=a[slot];
                    for(Mono m:expansion(orig)){
                        for(u32 b=1;b<(1u<<len(m.w));b*=2){
                            if(m.w&b)continue;
                            a[slot].w=m.w|b;
                            if(allowed(a[slot]))
                                omega.add(value,a[0],a[1],a[2],m.c);
                        }
                    }
                    a[slot]=orig;
                }
                checkzero(value,"colour lowering");
                colour++;
            }
        }
    }
    require(shorter==triples,"inconsistent cutoff basis size");
    cout<<"Three-chains in content (9,9), full "<<full
        <<", cutoff 15 "<<shorter<<".\n";
    cout<<"External lowering on "<<ext<<" triples and colour lowering on "
        <<colour<<" triples both vanish."<<endl;
}

inline void test4(const Forms& omega,const array<Atom,4>& a){
    Entry value{};
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
        int k=0;
        while(k==i||k==j)++k;
        int l=6-i-j-k;
        // CE order: the bracket precedes the two untouched factors.
        bracket(a[i],a[j],(i+j)%2?1:-1,[&](Atom r,int c){
            omega.add(value,r,a[k],a[l],c);
        });
    }
    checkzero(value,"four-chain");
}
void cocycles(const Forms& omega){
    int tallies[4]={};
    for(u32 n=0;n<mark;n++){
        if(popcount(n)!=9)continue;
        for(int i=1;i<16;i++)for(int j=i+1;j<17;j++){
            u32 x=part(n,0,i),y=part(n,i,j-i);
            if(x>=y||!allowed({x,E})||!allowed({y,E}))continue;
            for(int k=j+1;k<18;k++){
                u32 z=part(n,j,k-j),u=part(n,k,18-k);
                auto test=[&](Kind r,Kind t,int index){
                    if(!allowed({z,r})||!allowed({u,t}))return;
                    test4(omega,{{{x,E},{y,E},{z,r},{u,t}}});
                    tallies[index]++;
                };
                if(z<u){test(H,H,0);test(S,S,1);}
                test(H,S,2);
                if(y<z)test(E,F,3);
            }
        }
    }
    cout<<"Four-chain checks (eehh, eess, eehs, eeef): ";
    int total=0;
    for(auto n:tallies){cout<<n<<" ";total+=n;}
    cout<<"\nAll "<<total<<" differential columns annihilated by both forms."<<endl;
}

int main(int argc,char** argv){
    if(argc!=3||endian::native!=endian::little)return 2;
    try{
        dictionaries();matrix_products();
        Forms omega;
        readfile(argv[1],triples,15,1000000000000LL,
                 [&](const WordKey& w,const Entry& v){omega.insert(w,v);});
        cycle_check(argv[2],omega);
        lowering(omega);
        cocycles(omega);
    }catch(const exception& e){
        cerr<<e.what()<<endl;
        return 1;
    }
    return 0;
}
