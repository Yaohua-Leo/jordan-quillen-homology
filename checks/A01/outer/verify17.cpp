// Direct integral checks for eight cochains in input weight 17.
// Only the supplied triples and their values are read. All C4 and
// colour-lowering columns are constructed in the ordinary word basis.
// A word is encoded with a leading 1, followed by x=0 and y=1.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using Word = std::uint32_t;
using Triple = std::array<Word, 3>;
using Values = std::array<std::int32_t, 8>;
using Total = std::array<std::int64_t, 8>;
using Polynomial = std::vector<std::pair<Word, int>>;
constexpr int n = 17;
constexpr int max_len = n-2;
constexpr Word limit = Word(1) << (max_len+1);
using Bins = std::array<std::array<std::vector<Word>,max_len+1>,max_len+1>;
Bins jordan;
std::array<std::array<std::vector<Polynomial>,max_len+1>,max_len+1> scalar;
std::array<Word,limit> rev;
std::unordered_map<std::uint64_t, Values> table;

void require(bool ok,const char *message) {
    if (!ok) throw std::runtime_error(message);
}
int length(Word w) {return std::bit_width(w)-1;}
Word join(Word u,Word v) {
    int s=length(v);
    return (u<<s) | (v^(Word(1)<<s));
}
Word necklace(Word w) {
    const Word leading=Word(1)<<length(w), mask=leading-1;
    Word a=w&mask,best=a;
    for(int j=1;j<length(w);++j) {
        a=((a<<1)&mask)|(a>>(length(w)-1));
        best=std::min(a,best);
    }
    return leading|best;
}
void make_bases() {
    for(Word w=2;w<limit;++w) {
        Word r=1;
        for(Word z=w;z>1;z>>=1) r=(r<<1)|(z&1);
        rev[w]=r;
    }
    for(Word w=2;w<limit;++w) {
        const int m=length(w),x=m-std::popcount(w)+1;
        const Word r=rev[w],a=necklace(w),b=necklace(r);
        if(w<=r) jordan[m][x].push_back(w);
        // Reversal-odd vectors whose coefficients sum to zero on each
        // necklace. On distinct reversed necklaces subtract the anchor.
        if(a==b && w<r) scalar[m][x].push_back({{w,1},{r,-1}});
        if(a<b && w!=a) scalar[m][x].push_back({{w,1},{r,-1},{a,-1},{rev[a],1}});
    }
}
template<class F> void orientations(Word w,F fn) {
    fn(w);
    if(w!=rev[w]) fn(rev[w]);
}
std::uint64_t key(Triple t) {
    return (std::uint64_t(t[0])<<32)|(std::uint64_t(t[1])<<16)|t[2];
}
template<class F> void triples(int weight,int x,F fn) {
    for(int a=1;3*a<=weight;++a) for(int b=a;a+2*b<=weight;++b) {
        const int c=weight-a-b;
        for(int i=0;i<=a;++i) for(int j=0;j<=b;++j) {
            const int k=x-i-j;
            if(k<0 || k>c) continue;
            for(auto u:jordan[a][i]) for(auto v:jordan[b][j]) if(u<v)
                for(auto w:jordan[c][k]) if(v<w) fn(Triple{u,v,w});
        }
    }
}

void read_certificate(const char *file) {
    std::ifstream in(file,std::ios::binary);
    require(bool(in),"cannot read the cochain file");
    table.reserve(130000);
    std::size_t expected=0;
    triples(n,9,[&](Triple t){table.emplace(key(t),Values{});++expected;});
    require(expected==122798 && table.size()==expected,"wrong size of the triple basis");
    std::uint64_t prev=0;
    for(std::size_t i=0;i<expected;++i) {
        Triple t{};
        Values v{};
        in.read(reinterpret_cast<char*>(t.data()),3*sizeof(Word));
        in.read(reinterpret_cast<char*>(v.data()),8*sizeof(std::int32_t));
        require(bool(in),"incomplete cochain file");
        require(t[0]<t[1] && t[1]<t[2] && t[2]<limit,"invalid triple");
        const auto k=key(t);
        require(k>prev,"triples absent, duplicated or not lexicographic");
        prev=k;table.at(k)=v;
    }
    require(in.peek()==std::char_traits<char>::eof(),"trailing data");
    std::cout<<"Reconstructed "<<expected<<" weight-(9,8) raising triples.\n";
}

// Word coefficients are read on one representative of each output
// reversal orbit. It would be incorrect to add both representatives.
void term(Total &sum,Triple t,int pos,Word w,int sign) {
    if(w>rev[w]) return;
    t[pos]=w;
    if(t[0]==t[1] || t[0]==t[2] || t[1]==t[2]) return;
    for(int j=0;j<2;++j) for(int k=j+1;k<3;++k)
        if(t[j]>t[k]) {std::swap(t[j],t[k]);sign=-sign;}
    const auto &v=table.at(key(t));
    for(int j=0;j<8;++j) sum[j]+=std::int64_t(sign)*v[j];
}
void check_lowering() {
    std::size_t count=0;
    triples(n,10,[&](Triple t){
        Total sum{};
        for(int i=0;i<3;++i) orientations(t[i],[&](Word u){
            for(Word bit=1;bit<(Word(1)<<length(u));bit<<=1)
                if(!(u&bit)) term(sum,t,i,u|bit,1);
        });
        require(sum==Total{},"nonzero cochain on colour lowering");
        ++count;
    });
    require(count==99640,"wrong number of lowering columns");
    std::cout<<"All "<<count<<" colour-lowering columns from (10,7) vanish.\n";
}
void check_boundary(Triple t,const Polynomial &p,int reverse_sign) {
    // Order the three raising factors first. The differential replacing
    // the ith factor by its bracket with the fourth has positive sign in
    // that same slot. For h'=-h/2 multiply the column by 2, so the word
    // contributions are uv+vu. For a scalar the bracket gives uv-vu.
    Total sum{};
    for(int i=0;i<3;++i) orientations(t[i],[&](Word u){
        for(auto [v,z]:p) {
            term(sum,t,i,join(u,v),z);
            term(sum,t,i,join(v,u),reverse_sign*z);
        }
    });
    // At most 3*2*4*2=48 contributions of magnitude at most 2^31.
    require(sum==Total{},"nonzero cochain on a fourth boundary");
}
void check_boundaries() {
    std::size_t h=0,b=0;
    for(int d=1;d<=n-3;++d) for(int i=0;i<=d;++i) {
        triples(n-d,9-i,[&](Triple t){
            for(Word v:jordan[d][i]) {
                Polynomial p;
                orientations(v,[&](Word w){p.emplace_back(w,1);});
                check_boundary(t,p,1);++h;
            }
            for(const auto &p:scalar[d][i]) {check_boundary(t,p,-1);++b;}
        });
    }
    require(h+b==675976,"wrong number of fourth boundaries");
    std::cout<<"Cartan columns "<<h<<", scalar columns "<<b
             <<", total "<<h+b<<". All eight cochains vanish on every column.\n";
}
} // namespace

int main(int argc,char **argv) {
    try {
        require(argc==2,"expected a binary table of integer records");
        make_bases();
        read_certificate(argv[1]);
        check_lowering();
        check_boundaries();
        return 0;
    } catch(const std::exception &e) {
        std::cerr<<"Verification failed: "<<e.what()<<'\n';
        return 1;
    }
}
