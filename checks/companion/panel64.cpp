/* Optional double-precision, integer-exact panel for regenerating
   the native quartic and two-flag certificates. */
#include <algorithm>
#include <vector>
#include <cstdint>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using Z=int64_t;
static Z residue(Z x,Z p){x%=p;return x<0?x+p:x;}
static Z inv(Z x,Z p){
    Z a=p,b=x,u=0,v=1;
    while(b){
        Z k=a/b,t=a-k*b;a=b;b=t;
        t=u-k*v;u=v;v=t;
    }
    return residue(u,p);
}
static Z dot(const Z* a,const int* b,int n,Z p){
    Z s=0;
    for(int i=0;i<n;i++)s+=a[i]*b[i];
    return residue(s,p);
}
API void reduce_d(int m,int n,double*a,Z p){
    for(Z i=0;i<Z(m)*n;i++)a[i]=double(residue(Z(a[i]),p));
}
API int panel_d(int b,int n,const int* X,int* idx,double* out,Z p){
    std::vector<Z> A(b*b),row(b);
    std::vector<int> used(n);
    int r=0;
    for(int i=0;i<b;i++){
        std::fill(row.begin(),row.end(),0);
        row[i]=1;
        for(int j=0;j<r;j++){
            int a=X[idx[j]*b+i];
            for(int t=0;t<i;t++)row[t]-=a*A[j*b+t];
        }
        for(int q=0;q<i;q++)row[q]=residue(row[q],p);
        int c=0;
        Z z=0;
        for(;c<n;c++){
            if(used[c])continue;
            z=dot(row.data(),X+c*b,i+1,p);
            if(z)break;
        }
        if(!z)continue;
        z=inv(z,p);
        for(int t=0;t<=i;t++)row[t]=residue(row[t]*z,p);
        for(int j=0;j<r;j++){
            Z* a=A.data()+j*b;
            Z u=dot(a,X+c*b,i,p);
            if(u)for(int t=0;t<=i;t++)a[t]=residue(a[t]-u*row[t],p);
        }
        std::copy(row.begin(),row.end(),A.data()+r*b);
        idx[r]=c;
        r++;
        used[c]=1;
        if(r==n)break;
    }
    for(int i=0;i<r*b;i++)out[i]=double(A[i]);
    return r;
}
