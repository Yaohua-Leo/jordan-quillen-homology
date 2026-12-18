/*
 * Integral cup-product test in the ordinary exterior basis on the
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
using WordKey = array<u32,3>;
constexpr int total = 18;
constexpr int mark = 1<<total;
constexpr int N = 1<<18;        // d3 can have a 17-letter output beside one letter
constexpr int NC = 48620;       // binomial(18,9)
constexpr int triples = 1306851;

void require(bool ok, const string& message) {
    if (!ok) throw runtime_error(message);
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

struct Primitive {
    // Sorting the two cuts into a 136-element index avoids dense storage
    // for the much larger cube of absolute word labels.
    vector<i64> a;
    vector<int> slot;
    Primitive():slot(2*136*NC,-1){}
    int index(u32 x,u32 y,u32 z,bool scalar)const{
        int i=len(x),j=i+len(y);
        const int rank=byContent[join(join(x,y),z)-mark];
        if(rank<0)throw runtime_error("unexpected content");
        return (2*((j-1)*(j-2)/2+i-1)+scalar)*NC+rank;
    }
    void insert(const WordKey& w,const i64& val){
        const auto k=index(w[0],w[1],w[2]%mark,w[2]>=mark);
        require(slot[k]==-1,"duplicate triple");
        slot[k]=int(a.size());
        a.push_back(val);
    }
    inline void add(i64& out,Atom x,Atom y,Atom z,int c)const{
        // Place the weight-zero slot last. The other two slots are raising.
        if(x.k!=E){swap(x,z);swap(x,y);}
        else if(y.k!=E){swap(y,z);c=-c;}
        if(x.k!=E||y.k!=E||(z.k!=H&&z.k!=S))throw runtime_error("Cartan weight");
        if(x.w==y.w)return;
        if(x.w>y.w){swap(x,y);c=-c;}
        const int t=slot[index(x.w,y.w,z.w,z.k==S)];
        if(t<0)throw runtime_error("missing input triple");
        out+=c*a[t];
    }
};
void read_primitive(const char* path,Primitive& b){
    constexpr int limit=16;
    ifstream h(path,ios::binary);
    require(h.good(),"open raw input");
    WordKey prev{};
    for(int j=0;j<triples;++j){
        array<i64,4> row;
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
        require(row[3]>=-1000000&&row[3]<=1000000,
                "coefficient out of range");
        b.insert(w,row[3]);
    }
    require(h.peek()==EOF,"raw input contains extra rows");
}


// A weight-n cochain on two Lie factors takes values in Sym^4.
// On v_i with word a and v_j with word b it is omega(a,b) times
// the monomial of index i+j. Here v_0=e, v_1=-h/2, v_2=-f.
struct Form {
    int n;
    unordered_map<uint64_t,i64> data;
    static uint64_t key(u32 u,u32 v){return (uint64_t(u)<<32)|v;}
    explicit Form(int n):n(n){}
    i64 value(Atom a,Atom b)const{
        if(a.k==S||b.k==S||a.w==b.w||len(a.w)+len(b.w)!=n)return 0;
        auto pos=data.find(key(min(a.w,b.w),max(a.w,b.w)));
        if(pos==data.end())return 0;
        return a.w<b.w?pos->second:-pos->second;
    }
    void read(const char* path, int count){
        ifstream h(path,ios::binary);
        require(h.good(),"open two-cochain input");
        for(int j=0;j<count;++j){
            array<i64,3> row;
            h.read(reinterpret_cast<char*>(row.data()),sizeof(row));
            require(h.good(),"short two-cochain input");
            require(2<=row[0]&&row[0]<row[1]&&row[1]<(1<<n),"pair bounds");
            u32 a=row[0],b=row[1];
            require(allowed({a,E})&&allowed({b,E}),"wrong Jordan pivot");
            require(len(a)+len(b)==n&&2*(ones(a)+ones(b))==n,"wrong pair content");
            require(row[2]!=0&&row[2]>=-100&&row[2]<=100,"invalid nonzero value");
            require(data.emplace(key(a,b),row[2]).second,"repeated input pair");
        }
        require(h.peek()==EOF,"trailing pair data");
        cout<<"Weight "<<n<<": "<<data.size()<<" nonzero orbit pairs."<<endl;
    }
    void check_colour()const{
        // Test both root operators on adjacent weight spaces. External
        // multiplication is independent of the word indices, so using
        // e,e on the two factors suffices for each generator-colour test.
        int seen[2]={};
        for(u32 m=0;m<(1u<<n);++m){
            int e=popcount(m)-n/2;
            if(e!=-1&&e!=1)continue;
            for(int i=1;i<n;++i){
                u32 x=(1u<<i)|(m>>(n-i));
                u32 y=(1u<<(n-i))|(m&((1u<<(n-i))-1));
                if(x>=y||!allowed({x,E})||!allowed({y,E}))continue;
                i64 c=0;
                for(int side=0;side<2;side++){
                    Atom a[2]={{x,E},{y,E}};
                    auto before=a[side];
                    for(auto [w,v]:expansion(before)){
                        for(u32 b=1;b<(1u<<len(w));b<<=1){
                            if(bool(w&b)!=(e==1))continue;
                            a[side].w=w^b;
                            if(allowed(a[side]))c+=v*value(a[0],a[1]);
                        }
                    }
                }
                require(c==0,"colour highest or lowest condition");
                seen[e==1]++;
            }
        }
        cout<<"  Colour tests from adjacent contents "<<seen[0]<<" and "<<seen[1]<<endl;
    }
    void check_closed()const{
        // Use all matrix profiles, and order words within each factor
        // type. The five coefficients are tested in separate slots.
        int trials=0;
        for(u32 m=0;m<(1u<<n);++m){
            if(2*popcount(m)!=n)continue;
            for(int i=1;i<n-1;++i)for(int j=i+1;j<n;++j){
                u32 x=(1u<<i)|(m>>(n-i));
                u32 y=(1u<<(j-i))|((m>>(n-j))&((1u<<(j-i))-1));
                u32 z=(1u<<(n-j))|(m&((1u<<(n-j))-1));
                for(int a=0;a<4;++a)for(int b=a;b<4;++b)for(int c=b;c<4;++c){
                    if((a==b&&x>=y)||(b==c&&y>=z))continue;
                    Atom f[3]={{x,Kind(a)},{y,Kind(b)},{z,Kind(c)}};
                    if(!allowed(f[0])||!allowed(f[1])||!allowed(f[2]))continue;
                    array<i64,5> result{};
                    for(int r=0;r<3;++r)for(int s=r+1;s<3;++s){
                        int u=3-r-s;
                        bracket(f[r],f[s],(r+s)%2?1:-1,[&](Atom h,int co){
                            if(h.k!=S&&f[u].k!=S)
                                result[h.k+f[u].k]+=co*value(h,f[u]);
                        });
                    }
                    for(i64 w:result)require(w==0,"nonzero degree-three boundary pairing");
                    trials++;
                }
            }
        }
        cout<<"  Vanishing on "<<trials<<" degree-three columns, all profiles."<<endl;
    }
};
Form first(6),second(12);

// The coefficients (4,-3,4) on the three splittings of total index
// two give a highest-coordinate functional on the L(4) component of
// L(4) tensor L(4). Verify that it kills both lowering images.
constexpr int factor[3]={4,-3,4};
static_assert(4*factor[1]+3*factor[0]==0);
static_assert(3*factor[2]+4*factor[1]==0);

inline i64 product_top(const array<Atom,4>& a){
    for(auto b:a)if(b.k==S)return 0;
    require(a[0].k+a[1].k+a[2].k+a[3].k==2,"incorrect external weight");
    i64 ans=0;
    // Choose the two slots in the first ordered block. Each block
    // retains its internal order. The sign is the shuffle parity.
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){
        if(len(a[i].w)+len(a[j].w)!=6)continue;
        int k=0;
        while(k==i||k==j)++k;
        int l=6-i-j-k;
        i64 u=first.value(a[i],a[j]);
        i64 v=second.value(a[k],a[l]);
        int t=a[i].k+a[j].k;
        ans+=((i+j)%2?1:-1)*factor[t]*u*v;
    }
    return ans;
}
// Bound on integral arithmetic. Each bracket has at most 128 contributions
// of magnitude at most eight. The entries of the primitive have absolute
// value at most 10^6 and those of the two forms at most 100. Consequently
// every column evaluation has magnitude less than 10^10, within int64_t.
i64 nonzero=0,largest=0;
inline void test4(const Primitive& omega,const array<Atom,4>& a){
    i64 value=0;
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
        int k=0;
        while(k==i||k==j)++k;
        int l=6-i-j-k;
        // CE order: the bracket precedes the two untouched factors.
        bracket(a[i],a[j],(i+j)%2?1:-1,[&](Atom r,int c){
            omega.add(value,r,a[k],a[l],c);
        });
    }
    const i64 cup=product_top(a);
    if(value!=8*cup){
        cerr<<"Four-chain ";
        for(auto [w,k]:a)cerr<<"("<<int(k)<<","<<w<<") ";
        cerr<<" beta*d4="<<value<<" cup="<<cup<<endl;
        throw runtime_error("Cup identity failed");
    }
    if(cup)nonzero++;
    largest=max(largest,abs(cup));
}
void verify_product(const Primitive& omega){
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
    cout<<"\nAll "<<total<<" columns satisfy beta*d4 = 8*cup.\n";
    cout<<"Nonzero product columns "<<nonzero<<", max absolute value "<<largest<<endl;
    require(total==4738069&&nonzero,"incorrect four-chain dimensions or zero product cochain");
}


int main(int argc,char**argv){
    if(argc!=4||endian::native!=endian::little)return 2;
    try{
        dictionaries();
        matrix_products();
        first.read(argv[1],22);first.check_colour();first.check_closed();
        second.read(argv[2],816);second.check_colour();second.check_closed();
        Primitive b;
        read_primitive(argv[3],b);
        cout<<"Loaded all "<<b.a.size()<<" entries of the primitive."<<endl;
        verify_product(b);
    }catch(const exception& e){
        cerr<<e.what()<<endl;
        return 1;
    }
    return 0;
}
