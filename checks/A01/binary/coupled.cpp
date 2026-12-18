/* Chevalley--Eilenberg maps on the colour and external highest weights.
   C++20, prime 101. Labels s(a,b) use twice the angular momenta. */
#include <algorithm>
#include <cassert>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>
using namespace std;
constexpr int P=101;
static int red(int64_t a){return int((a%P+P)%P);}
int inverse[P],C[64][64];
static inline int inv(int t){assert(red(t)!=0);return inverse[red(t)];}
double seconds(){static const auto start=chrono::steady_clock::now();return chrono::duration<double>(chrono::steady_clock::now()-start).count();}
using Linear=vector<pair<int,int>>;
int parity(int x){return x%2?P-1:1;}
using S=int;
int spin(int a,int b){return 64*a+b;}
int x(S a){return a>>6;}
int y(S a){return a&63;}
bool tri(int a,int b,int c){return ((a+b+c)%2==0&&abs(a-b)<=c&&c<=a+b);}
bool coupled(S a,S b,S c){return tri(x(a),x(b),x(c))&&tri(y(a),y(b),y(c));}
int flip(S a,S b,S c){return parity((x(a)+x(b)-x(c)+y(a)+y(b)-y(c))/2);}
template<class F> void each(S a,S b,F run){
 for(int i=abs(x(a)-x(b));i<=x(a)+x(b);i+=2)
  for(int j=abs(y(a)-y(b));j<=y(a)+y(b);j+=2)run(spin(i,j));
}
int norm(int a,int b,int c){
 int r=(a+b-c)/2,u=0;
 for(int i=0;i<=r;i++)u+=C[r][i]*C[r][i]*inv(C[a][i]*C[b][r-i]);
 return red(u);
}
// Coefficient at (i,j) in the image of the q-th monomial of V_c.
int emb(int a,int b,int c,int q,int i,int j){
 int r=(a+b-c)/2;
 if(i+j!=q+r||min(i,j)<0||i>a||j>b||q<0||q>c)return 0;
 int t=0;
 for(int k=max(0,r-j);k<=min(i,r);k++)
  t+=((k&1)?-1:1)*C[r][k]*C[a-r][i-k]*C[b-r][j-r+k];
 return red(red(t)*inv(C[c][q]));
}
static unordered_map<uint64_t,int> rcache;
int R(int a,int b,int c,int d,int e,int f){
 if(!tri(a,b,e)||!tri(e,c,d)||!tri(b,c,f)||!tri(a,f,d))return 0;
 if(!a||!b||!c)return 1;
 uint64_t key=a+64LL*(b+64LL*(c+64LL*(d+64LL*(e+64LL*f))));
 auto it=rcache.find(key);if(it!=rcache.end())return it->second;
 int u=(e+c-d)/2,v=(a+b-e)/2,w=(a+f-d)/2;
 int t=0;
 for(int i=0;i<=u;i++){
  int j=i+v,k=u-i;
  if(j>b||k>c)continue;
  int h=emb(e,c,d,0,i,k)*emb(a,b,e,i,0,j)%P;
  t+=h*emb(b,c,f,w,j,k)*inv(C[b][j]*C[c][k]);
 }
 return rcache[key]=red(red(t)*C[f][w]*inv(norm(b,c,f)));
}
int rec(S a,S b,S c,S d,S e,S f){
 return R(x(a),x(b),x(c),x(d),x(e),x(f))*R(y(a),y(b),y(c),y(d),y(e),y(f))%P;
}
void init(){
 for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inverse[i]=j;
 for(int i=0;i<64;i++){C[i][0]=1;for(int j=1;j<=i;j++)C[i][j]=(C[i-1][j-1]+C[i-1][j])%P;}
 for(int a=0;a<=7;a++)for(int b=0;b<=7;b++)for(int c=0;c<=7;c++)for(int d=0;d<=a+b+c;d++)
  for(int e=abs(a-b);e<=a+b;e+=2)if(tri(e,c,d))for(int g=abs(a-b);g<=a+b;g+=2)if(tri(g,c,d)){
   int s=0;
   for(int f=abs(c-b);f<=c+b;f+=2)s+=R(a,b,c,d,e,f)*R(c,b,a,d,f,g);
   assert(red(s)==(e==g));
  }
}
struct Module{
 int n,cap; S d;
 vector<vector<S>> ir;
 map<pair<int,int>,Linear> drop,ins;
};
vector<Module> A;
unordered_map<uint64_t,Linear> B;
uint64_t ab(int a,int b){return (uint64_t(a)<<32)|b;}
void load(const string&file){
 ifstream f(file);assert(f.good());char op;
 while(f>>op){
  int a,b,c,d;
  if(op=='A'){
   f>>a>>b>>c>>d;Module m;
   m.n=a;m.d=spin(b,c);m.cap=d;m.ir.resize(d+1);m.ir[0].push_back(0);
   A.push_back(std::move(m));
  }else if(op=='S'){
   f>>a>>b>>c;A.back().ir[a].push_back(spin(b,c));
  }else{
   f>>a>>b>>c>>d;
   if(op=='D')A.back().drop[{a,b}].emplace_back(c,d);
   else if(op=='I')A.back().ins[{a-1,b}].emplace_back(c,d);
   else {assert(op=='B');B[ab(a,b)].emplace_back(c,d);}
  }
 }
 for(auto &[k,L]:B){
  int a=k>>32,b=uint32_t(k);
  for(auto [c,z]:L){
   assert(a<c&&b<c&&A[c].n==A[a].n+A[b].n&&coupled(A[a].d,A[b].d,A[c].d));
   auto &V=B.at(ab(b,a));int v=0;
   for(auto l:V)if(l.first==c)v=l.second;
   assert(red(v+flip(A[a].d,A[b].d,A[c].d)*z)==0);
  }
 }
}
struct Cell{
 int a,q,r; S in,out;
 S rep()const{return A[a].ir[q][r];}
};
using Path=vector<Cell>;
uint64_t extend(uint64_t code,Cell s){
 // This hash is used for searching only. The enumeration checks injectivity.
 uint64_t w=(uint64_t(s.a)<<36)|(uint64_t(s.q)<<28)|(uint64_t(s.r)<<14)|s.out;
 assert(s.r<16384&&s.out<16384&&s.q<256);
 uint64_t v=(w^code)*0x9e3779b185ebca87ULL;
 return (v^(v>>33))*0xd6e8feb86659fd93ULL;
}
uint64_t encode(const Path& v){uint64_t s=0;for(auto t:v)s=extend(s,t);return s;}
#ifdef DET20
constexpr int WEIGHT=20,COLOUR=0,EXTERNAL=0;
#elif defined(PLANE_CE)
const int EXTERNAL=getenv("JQ_EXTERNAL")?atoi(getenv("JQ_EXTERNAL")):2;
const int WEIGHT=getenv("JQ_WEIGHT")?atoi(getenv("JQ_WEIGHT")):19;
const int COLOUR=getenv("JQ_COLOUR")?atoi(getenv("JQ_COLOUR")):1;
#else
constexpr int WEIGHT=19,COLOUR=1,EXTERNAL=2;
#endif
int total=WEIGHT,colour=COLOUR,external=EXTERNAL;
template<class F> void enumerate(int p,F act){
 Path path;
 auto step=[&](auto self,int a0,int n,int left,S in)->void{
  if(!left){if(!n&&in==spin(colour,external))act(path);return;}
  if(x(in)>n+colour||y(in)>2*left+external||left>n)return;
  if(left==1)a0=int(lower_bound(A.begin()+a0,A.end(),n,[](const Module& v,int t){return v.n<t;})-A.begin());
  for(int a=a0;a<(int)A.size();a++){
   Module &m=A[a];
   if(m.n*left>n)break;
   if(left==1&&!coupled(in,m.d,spin(colour,external)))continue;
   for(int q=1;q<=min(left,m.cap);q++){
    int t=n-m.n*q,h=left-q;
    if(!h&&t)continue;
    if(h&&t>h*A.back().n)continue;
    for(int r=0;r<int(m.ir[q].size());r++)
     each(in,m.ir[q][r],[&](S out){
      if(!h&&out!=spin(colour,external))return;
      if(x(out)>t+colour||y(out)>2*h+external)return;
      path.push_back({a,q,r,in,out});self(self,a+1,t,h,out);path.pop_back();
     });
   }
  }
 };
 step(step,0,total,p,0);
}
// For a change from L to L' with the carried spin h, recouple
// ((L' h)_L A)_R to ((L' B)_J l)_R.  The middle map h A -> B l
// is the identity, a removal, a bracket, or an insertion.
template<class F> void local(const Cell& v,S left,S h,S target,S l,int mode,S yspin,S mid,F emit){
 auto a=v.rep();S orig=v.in,right=v.out;
 if(mode==3){
  int u=rec(left,h,a,right,orig,target);
  if(u)emit(right,u);return;
 }
 if(mode==1){
  each(left,target,[&](S j){
   int u=rec(l,target,left,right,a,j);
   if(u)emit(j,u);
  });return;
 }
 if(mode==4){
  int w=rec(target,yspin,h,a,mid,l)*flip(yspin,h,l)%P;
  if(w)each(left,target,[&](S j){
   int u=w*rec(l,target,left,right,a,j)%P;
   if(u)emit(j,u);
  });return;
 }
 each(left,target,[&](S j){
  if(!coupled(j,l,right))return;
  int t=0;
  each(h,a,[&](S f){
   if(!coupled(left,f,right)||!coupled(target,l,f))return;
   int c=rec(left,h,a,right,orig,f)*flip(h,a,f)%P;
   if(mode==2)c=c*rec(target,yspin,h,f,a,l)%P*flip(yspin,h,l)%P;
   t+=c*rec(l,target,left,right,f,j);
  });
  if(t%P)emit(j,t%P);
 });
}

int cut=0;
bool adaptive=false;
struct Deletion{
 // key = low weight, low CE length, colour spin, external spin
 map<array<int,5>,unordered_map<uint64_t,int>> indices;
 ofstream out;
 Deletion(const string& filename):out(filename,ios::binary){assert(out.good());}
 void enter(const Path& v){
  if(adaptive)cut=max(3,A[v.back().a].n-1);
  int n=0,p=0;S s=0;
  uint64_t old=0,tail=0;
  for(auto b:v){
    if(A[b.a].n<=cut){s=b.out;n+=A[b.a].n*b.q;p+=b.q;old=extend(old,b);}
    else tail=extend(tail,b);
  }
  array<int,5> key{n,p,x(s),y(s)/2,cut};
  auto &idx=indices[key];
  int i=idx.emplace(old,int(idx.size())).first->second;
  int dat[]={n,p,x(s),y(s)/2,i,int(tail),int(tail>>32)};
  out.write((char*)dat,sizeof(dat));
  if(adaptive)out.write((char*)&cut,4);
 }
};
void export_paths(int n,int p,const string& target){
 total=n;colour=COLOUR;external=EXTERNAL;cut=3;
 Deletion out(target);
 enumerate(p,[&](const Path& v){out.enter(v);});
}
struct Basis{
 unordered_map<uint64_t,int> id;
 vector<int> last;
 Basis(int p){
  enumerate(p,[&](const Path &z){
    auto q=id.emplace(encode(z),int(id.size()));
    assert(q.second);
    last.push_back(A[z.back().a].n);
  });
 }
};
struct MapBuilder{
 const Path& old;
 const Basis& rows;
 int t;
 int before[16];
 uint64_t prefixes[16];
 Linear result;
 MapBuilder(const Path &v,const Basis&r):old(v),rows(r),t(int(v.size())){
  before[0]=0;prefixes[0]=0;
  for(int i=0;i<t;i++){
   before[i+1]=before[i]+old[i].q;
   prefixes[i+1]=extend(prefixes[i],old[i]);
  }
 }
 uint64_t add(int i,int l,int u,S a,uint64_t s){
  return l==0?s:extend(s,Cell{i,l,u,0,a});
 }
 void finish(int i,S left,uint64_t s,int c){
  for(;i<t;i++){assert(left==old[i].in);s=extend(s,old[i]);left=old[i].out;}
  assert(left==spin(colour,external));
  result.emplace_back(rows.id.at(s),c);
 }
 void onward(int i,S left,uint64_t s,int c,int dest){
  S h=A[dest].d;
  if(i==t||old[i].a>=dest){
   bool found=i<t&&old[i].a==dest;
   S oldL=(i?old[i-1].out:0);
   Cell v=found?old[i]:Cell{dest,0,0,oldL,oldL};
   auto &m=A[dest];
   auto it=m.ins.find({v.q,v.r});if(it==m.ins.end())return;
   int z=c*parity(before[i])%P;
   for(auto [b,k]:it->second){
    auto target=m.ir[v.q+1][b];
    local(v,left,h,target,0,3,0,0,[&](S r,int u){
      finish(i+found,r,add(dest,v.q+1,b,r,s),z*k*u%P);
    });
   }
  }else{
   auto v=old[i];
   local(v,left,h,v.rep(),h,0,0,0,[&](S r,int u){
    onward(i+1,r,add(v.a,v.q,v.r,r,s),c*u%P,dest);
   });
  }
 }
 void second(int i,int j,S left,uint64_t s,int c,int a){
  auto v=old[i];
  S h=A[a].d;
  if(i<j){
   local(v,left,h,v.rep(),h,0,0,0,[&](S r,int u){
    second(i+1,j,r,add(v.a,v.q,v.r,r,s),c*u%P,a);
   });return;
  }
  auto &m=A[v.a];
  auto &bs=B.at(ab(a,v.a));
  for(auto [b,k]:m.drop[{v.q,v.r}]){
   auto target=m.ir[v.q-1][b];
   for(auto [dest,y]:bs){
    local(v,left,h,target,A[dest].d,2,m.d,0,[&](S r,int u){
     onward(i+1,r,add(v.a,v.q-1,b,r,s),c*k%P*y*u%P,dest);
    });
   }
  }
 }
  // Interior product by the dual of the lowest monomial in the
  // weight-one summand. Move the removed letter to the right through
  // the remaining tensor factors, keeping the exterior signs in drop.
  void carry(int i,S left,S h,uint64_t s,int c) {
    if(i==t){
      assert(left==spin(1,2));
      result.emplace_back(rows.id.at(s),c);
      return;
    }
    auto v=old[i];
    local(v,left,h,v.rep(),h,0,0,0,[&](S r,int u){
      carry(i+1,r,h,add(v.a,v.q,v.r,r,s),c*u%P);
    });
  }
  void markcol(){
    if(old.front().a!=0 || A[old.back().a].n>11)return;
    auto v=old[0];
    auto &m=A[0];
    assert(m.n==1&&m.d==spin(1,2)&&v.in==0);
    for(auto [r,z]:m.drop[{v.q,v.r}]){
      S remaining=m.ir[v.q-1][r];
      carry(1,remaining,m.d,add(0,v.q-1,r,remaining,0),z);
    }
  }
 void mapcol(){
  for(int i=0;i<t;i++){
   auto v=old[i];
   auto &m=A[v.a];
  for(int j=i;j<t;j++){
    if(m.n+A[old[j].a].n<=cut)continue;
    if(i==j&&v.q==1)continue;
    auto bc=B.find(ab(v.a,old[j].a));if(bc==B.end())continue;
    int sgn=parity(before[i]+before[j]-(j!=i));
    for(auto [r,z]:m.drop[{v.q,v.r}]){
     if(i!=j){
      local(v,v.in,0,m.ir[v.q-1][r],m.d,1,0,0,[&](S b,int c){
       second(i+1,j,b,add(v.a,v.q-1,r,b,prefixes[i]),sgn*z*c%P,v.a);
      });
     }else{
      for(auto [b,k]:m.drop[{v.q-1,r}])for(auto [dest,y]:bc->second){
       local(v,v.in,m.d,m.ir[v.q-2][b],A[dest].d,4,m.d,m.ir[v.q-1][r],[&](S a,int u){
        onward(i+1,a,add(v.a,v.q-2,b,a,prefixes[i]),51*z%P*k%P*y*u%P,dest);
       });
      }
     }
    }
   }
  }
 }
 Linear column(){
  mapcol();sort(result.begin(),result.end());
  Linear out;
  for(auto [k,c]:result){
   if(out.empty()||out.back().first!=k)out.emplace_back(k,c);
   else out.back().second=(out.back().second+c)%P;
  }
  out.erase(remove_if(out.begin(),out.end(),[](auto e){return !e.second;}),out.end());
  return out;
 }
};
using Mat=vector<Linear>;
Mat build(int p,Basis& rows){
 Mat M;size_t entries=0;
 enumerate(p,[&](const Path&path){
  MapBuilder b(path,rows);auto v=b.column();entries+=v.size();
  M.push_back(std::move(v));
  if(M.size()%10000==0)cerr<<seconds()<<"  building d"<<p<<" columns "<<M.size()<<" "<<entries<<endl;
 });
 cerr<<seconds()<<" d"<<p<<" rows "<<rows.id.size()<<" cols "<<M.size()<<" nnz "<<entries<<endl;
 return M;
}
void checkzero(const Mat& L,const Mat&R,int n){
 vector<int> v(n);
 vector<int> touched;
 for(int i=0;i<int(R.size());i++){
  for(auto [a,x]:R[i])for(auto [b,y]:L.at(a)){
   if(v[b]==0)touched.push_back(b);
   v[b]+=x*y;
  }
  for(int b:touched){
   if(v[b]%P!=0){cerr<<"Nonzero composite at "<<i<<" "<<b<<" residue "<<v[b]%P<<endl;abort();}
   v[b]=0;
  }
  touched.clear();
 }
 cout<<"Zero composite verified."<<endl;
}

void save(const string& path,const Mat&M,int n){
 ofstream f(path,ios::binary);assert(f.good());
 auto put=[&](int u){f.write((char*)&u,sizeof(u));};
 put(n);put(int(M.size()));for(auto &v:M)put(int(v.size()));
 for(auto &v:M)for(auto [k,x]:v)put(k*128+x);
 assert(f.good());
}
void locals(int threshold,const string &output){
 ofstream f(output,ios::binary);
 auto put=[&](int x){f.write((char*)&x,sizeof(x));};
 while(A.back().n>threshold)A.pop_back();
 for(auto &[k,L]:B)L.erase(remove_if(L.begin(),L.end(),[](auto r){return r.first>=int(A.size());}),L.end());
 for(total=0;total<=WEIGHT;++total){
  int q=WEIGHT-total;
  if(q&&q<=threshold)continue;
  if(adaptive && (threshold==3 ? q%4!=0 : (!q || q%(threshold+1)!=0)))continue;
  for(colour=total%2;colour<=q+COLOUR&&colour<=total;colour+=2)
#ifdef PLANE_CE
   if(colour>=COLOUR-q && (q || colour==COLOUR))
#endif
   for(external=0;external<=EXTERNAL+2*(q/(threshold+1));external+=2){
    if(q==0&&external!=EXTERNAL)continue;
    for(int p=max(1,(total+threshold-1)/threshold);p<=min(total,12);p++){
     Basis a(p-1);
     if(a.id.empty())continue;
     Mat M;
     enumerate(p,[&](const Path&path){
      MapBuilder b(path,a);auto v=b.column();
      M.push_back(std::move(v));
     });
     if(M.empty())continue;
     put(total);put(colour);put(external);put(p);put(int(a.id.size()));put(int(M.size()));
     for(auto &v:M)put(int(v.size()));
     for(auto &v:M)for(auto [k,x]:v)put(k*128+x);
    }
   }
  cerr<<"Local "<<total<<" time "<<seconds()<<endl;
 }
}
vector<int8_t> readflags(string path){
 ifstream f(path,ios::binary);assert(f.good());
 return vector<int8_t>(istreambuf_iterator<char>(f),istreambuf_iterator<char>());
}
void restricted(const string &pre,int p){
 int bound=getenv("W19_MAX")?atoi(getenv("W19_MAX")):WEIGHT;
 for(auto &[k,L]:B)L.erase(remove_if(L.begin(),L.end(),[&](auto u){return A[u.first].n>bound;}),L.end());
 auto row=readflags(pre+"-r.bin"),col=readflags(pre+"-c.bin");
 cut=3;
 Basis r(p-1);
 assert(r.id.size()==row.size());
 auto put=[](ofstream&f,int x){f.write((char*)&x,sizeof(x));};
 ofstream f(pre+"-entries.bin",ios::binary);assert(f.good());
 vector<int> sizes;
 int j=0;
 size_t count=0;
 enumerate(p,[&](const Path&path){
   if(!col.at(j++))return;
   if(adaptive&&A[path.back().a].n>=bound+1){sizes.push_back(0);return;}
   if(adaptive)cut=max(3,A[path.back().a].n-1);
   MapBuilder b(path,r);auto v=b.column();int a=0;
   for(auto [k,c]:v)if(row.at(k)){put(f,128*k+c);a++;}
   count+=a;sizes.push_back(a);
   if(sizes.size()%25000==0)cerr<<seconds()<<" written "<<sizes.size()<<" nz "<<count<<endl;
 });
 assert(f.good());assert(j==(int)col.size());
 ofstream g(pre+"-ptr.bin",ios::binary);
 for(int n:sizes)put(g,n);
 cout<<seconds()<<" done "<<p<<" "<<sizes.size()<<" "<<count<<endl;
}
vector<int8_t> vector_in(const string& path){
  auto w=readflags(path);
  for(auto v:w)assert(v>=0&&v<P);
  return w;
}
void save_vector(const string& path,const vector<int>& v){
  ofstream file(path,ios::binary);
  for(auto a:v)file.put(static_cast<char>(red(a)));
  assert(file.good());
}
void truncate_lie(int d){
  while(A.back().n>d)A.pop_back();
  for(auto &[k,L]:B)L.erase(remove_if(L.begin(),L.end(),[](auto r){return r.first>=int(A.size());}),L.end());
}
void mark_op(string file,string mode,string input,string output){
  seconds();init();load(file);cut=0;
  int j=5;
  bool dual=mode=="annihilate";
  bool mark=mode=="mark";
  assert(dual||mark||mode=="cycle");
  if(dual)truncate_lie(11);
  vector<Module> tail;
  if(mark)while(A.back().n>11){
    tail.push_back(std::move(A.back()));
    A.pop_back();
  }
  total=mark||dual?19:20;colour=mark||dual?1:0;external=2*colour;
  Basis r(j-1);
  assert(r.id.size()==(mark||dual?1202191:682651));
  if(mark){
    while(!tail.empty()){
      A.push_back(std::move(tail.back()));
      tail.pop_back();
    }
    total=20;colour=external=0;
  }
  auto v=vector_in(input);
  assert(v.size()==(dual?1202191:1201878));
  vector<int> res(dual?2157426:r.id.size());
  int col=0;
  enumerate(j,[&](const Path& path){
    int idx=col++;
    if(!dual&&!v[idx])return;
    if(idx%100000==0)cerr<<mode<<" "<<idx<<" seconds "<<seconds()<<endl;
    MapBuilder b(path,r);
    if(mark)b.markcol();else b.mapcol();
    for(auto [i,c]:b.result){
      assert(i>=0&&i<int(r.id.size()));
      if(dual)res[idx]=red(res[idx]+c*v[i]);
      else res[i]=red(res[i]+c*v[idx]);
    }
  });
  assert(col==(dual?2157426:1201878));
  int count=0;
  for(auto x:res)count+=x!=0;
  cout<<mode<<" source "<<col<<" target "<<r.id.size()<<" nonzeros "<<count<<" seconds "<<seconds()<<endl;
  save_vector(output,res);
  if(!mark)assert(!count);
}

int main(int argc,char**argv){
 if(argc==5&&(string(argv[2])=="cycle"||string(argv[2])=="mark"||string(argv[2])=="annihilate")){
  mark_op(argv[1],argv[2],argv[3],argv[4]);return 0;
 }
 adaptive=getenv("W19_ADAPT")!=nullptr;
 if(argc==5&&string(argv[2])=="filtered"){
  seconds();init();load(argv[1]);
#ifdef PLANE_CE
  truncate_lie(max(7,WEIGHT-8));
#endif
  restricted(argv[4],atoi(argv[3]));return 0;
 }
 if(argc==5&&string(argv[2])=="index"){
  seconds();init();load(argv[1]);
#ifdef PLANE_CE
  truncate_lie(max(7,WEIGHT-8));
#endif
  export_paths(WEIGHT,atoi(argv[3]),argv[4]);return 0;
 }
 if(argc==5&&string(argv[2])=="locals"){
  seconds();init();load(argv[1]);locals(atoi(argv[3]),argv[4]);return 0;
 }
 assert(argc>=6);
 seconds();init();load(argv[1]);total=atoi(argv[2]);colour=atoi(argv[3]);external=atoi(argv[4]);
 int p=atoi(argv[5]);
 if(getenv("W19_CUT"))cut=atoi(getenv("W19_CUT"));
 Basis a(p-1);
 auto M=build(p,a);
 if(argc>6&&string(argv[6])!="-")save(argv[6],M,int(a.id.size()));
 if(argc>7){
  Basis b(p);assert(M.size()==b.id.size());
  auto R=build(p+1,b);
  checkzero(M,R,int(a.id.size()));
  if(string(argv[7])!="-")save(argv[7],R,int(b.id.size()));
 }
 return 0;
}
