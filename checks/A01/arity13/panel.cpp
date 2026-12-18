/* Optional accelerator for exact elimination over F_101. No floating
   point division is used. Every float argument represents an exact integer.
   For example clang++ -static -O3 -shared -march=native panel.cpp -o panel.dll */
#include <algorithm>
#include <cassert>
#include <vector>
#include <numeric>
#include <cstdint>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
constexpr int p=101;
static int red(int x) {
    int r=x%p;
    return r<0?r+p:r;
}
static int inverse(int x){
    int a=1;
    for(int i=1;i<p;i++){
        a=(x*i)%p;
        if(a==1)return i;
    }
    return 0;
}
static int dot(const int *a, const int *b,int n){
    int t=0;
    for(int i=0;i<n;i++)t+=a[i]*b[i];
    return red(t);
}
API void reduce_mod(int rows,int n,int stride,float *a){
    for(int i=0;i<rows;i++,a+=stride){
        for(int j=0;j<n;j++)a[j]=static_cast<float>(red(static_cast<int>(a[j])));
    }
}
// Input is a small panel transposed to n rows and b columns. At the end,
// R times the panel is a row basis whose pivot submatrix is the identity.
API int panel(int b,int n,const int *a,int *js,float *R,int *rec){
    if(b>1024 || b<=0 || n<=0)return -1;
    std::vector<int> buf(b*b), row(b),used(n);
    int r=0;
    for(int i=0;i<b;i++){
        std::fill(row.begin(),row.end(),0);
        row[i]=1;
        for(int k=0;k<r;k++){
            int f=a[js[k]*b+i];
            const int *q=buf.data()+k*b;
            for(int u=0;u<i;u++)row[u]-=f*q[u];
        }
        for(int u=0;u<i;u++)row[u]=red(row[u]);
        int j=0,m=0;
        for(;j<n;j++){
            if(used[j])continue;
            m=dot(row.data(),a+j*b,i+1);
            if(m)break;
        }
        if(m==0)continue;
        rec[2*r]=i;
        rec[2*r+1]=m;
        int z=inverse(m);
        for(int u=0;u<=i;u++)row[u]=red(z*row[u]);
        for(int k=0;k<r;k++){
            int *q=buf.data()+k*b;
            m=dot(q,a+j*b,i);
            if(!m)continue;
            for(int u=0;u<=i;u++)q[u]=red(q[u]-m*row[u]);
        }
        js[r]=j;
        used[j]=1;
        std::copy(row.begin(),row.end(),buf.data()+r*b);
        r++;
        if(r==n)break;
    }
    for(int i=0;i<r*b;i++)R[i]=(float)buf[i];
    return r;
}
API void extract(int m,int n,int stride,int k,float *A,const int *js,
                 float *L,const int *dst,const int *src,int ns){
    for(int i=0;i<m;i++,A+=stride,L+=k){
        for(int j=0;j<k;j++)L[j]=A[js[j]];
        for(int j=0;j<ns;j++)A[dst[j]]=A[src[j]];
    }
}
// Accumulate a sparse selection of additional rows into a fixed set of
// destination rows. The resulting matrix always gives a rank lower bound.
API void mix(int8_t *A,int cols,int m,int f,const int *to,const int *coef,
             const int *indptr,const int *idx,const int *val) {
    for(int i=0;i<m;i++){
        for(int k=0;k<f;k++) {
            int8_t *q=A+int64_t(to[i*f+k])*cols;
            int a=coef[i*f+k];
            for(int j=indptr[i];j<indptr[i+1];j++){
                int x=idx[j];
                q[x]=(q[x]+a*val[j])%p;
            }
        }
    }
}
