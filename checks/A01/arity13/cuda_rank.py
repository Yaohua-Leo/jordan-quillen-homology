"""Optional CUDA/CUBLAS int8 modular accelerator for centroid ranks over F_101.
The rank logic is the same as in eliminate.py. All GPU products use signed
integer inputs and int32 accumulation. The rank update uses at most 1024
products in [0,10000] per accumulator. The general product and sparse
left product use at most 100000 such products, still below 2**31.
CUDA and the panel library are optional
for replay. Set JQ_CUDA to a directory with the NVIDIA runtime libraries.
"""
import ctypes as C
import os,sys,time
from pathlib import Path
import numpy as np
from eliminate import pivot_panel
I=C.c_int
U=C.c_uint
P=C.c_void_p
S=C.c_size_t
byref=C.byref

kernels=r'''
extern "C" __global__ void scatter(signed char* A, int m, int n, const int *r){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) A[(long long)r[i]*n+i]=1;
}
extern "C" __global__ void specht(const signed char* A, signed char* B,
     const int* meta,int f,int n,int m,int start){
    int q=blockIdx.x*blockDim.x+threadIdx.x;
    int i=q/n+start,j=q%n;
    if(i>=m)return;
    long long z=(long long)i*n+j;
    B[z]=(meta[i]*A[z]+meta[i+f]*A[(long long)meta[i+2*f]*n+j])%101;
}
extern "C" __global__ void sparse_left(const int* ia,const int* ja,const int* v,
    const signed char *B,int n,int m,int start,signed char *C){
    int q=blockIdx.x*blockDim.x+threadIdx.x;
    int i=q/n+start,j=q%n;
    if(i>=m)return;
    int s=0;
    for(int k=ia[i];k<ia[i+1];k++) s+=v[k]*int(B[(long long)ja[k]*n+j]);
    C[(long long)i*n+j]=s%101;
}
extern "C" __global__ void pack(const signed char* A,int lda,int m,int k,int kk,
                                 const int* js,signed char* L) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    int i=x/kk, j=x%kk;
    if(i<m) L[x]=(j<k? A[(long long)i*lda+js[j]] : 0);
}
extern "C" __global__ void permute(signed char* A,int lda,int m,int ns,
                                    const int* dst,const int* src){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    int i=x/ns, j=x%ns;
    if(i<m) A[(long long)i*lda+dst[j]]=A[(long long)i*lda+src[j]];
}
extern "C" __global__ void convert(const int* Z,int m,signed char* B) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<m) B[i]=Z[i]%101;
}
extern "C" __global__ void update(signed char* A,int lda,const int* Z,int n,int m){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    int i=x/n,j=x%n;
    if(i<m){
        long long q=(long long)i*lda+j;
        A[q]=(int(A[q])+101*103000-Z[x])%101;
    }
}
'''
def check(code):
    if code:
        raise RuntimeError('CUDA call failed',code)

def upward(n,step=32):return ((n+step-1)//step)*step

def library(home,pat):
    items=sorted(Path(home).glob(pat))
    if not items:raise FileNotFoundError(pat)
    return C.CDLL(str(items[-1]))

class Cuda:
    def __init__(self):
        self.driver=C.CDLL('nvcuda.dll' if os.name=='nt' else 'libcuda.so.1')
        self.d=self.driver
        check(self.d.cuInit(0))
        device=I()
        check(self.d.cuDeviceGet(byref(device),0))
        self.ctx=P()
        check(self.d.cuDevicePrimaryCtxRetain(byref(self.ctx),device))
        check(self.d.cuCtxSetCurrent(self.ctx))
        path=Path(os.environ['JQ_CUDA']).resolve()
        if os.name=='nt':
            self.home=os.add_dll_directory(str(path))
            self.builtins=library(path,'nvrtc-builtins64_*.dll')
            self.rt=library(path,'nvrtc64_*_0.dll')
            self.lt=library(path,'cublasLt64_*.dll')
            self.blas=library(path,'cublas64_*.dll')
        else:
            self.rt=library(path,'libnvrtc.so*')
            self.blas=library(path,'libcublas.so*')
        self.handle=P()
        check(self.blas.cublasCreate_v2(byref(self.handle)))
        check(self.blas.cublasSetMathMode(self.handle,0))
        pr=P()
        check(self.rt.nvrtcCreateProgram(byref(pr),kernels.encode(),b"eliminate.cu",0,None,None))
        opts=(C.c_char_p*2)(b"--gpu-architecture=compute_80",b"--std=c++17")
        status=self.rt.nvrtcCompileProgram(pr,len(opts),opts)
        if status:
            sz=S()
            self.rt.nvrtcGetProgramLogSize(pr,byref(sz))
            buf=C.create_string_buffer(sz.value)
            self.rt.nvrtcGetProgramLog(pr,buf)
            raise RuntimeError(buf.value)
        sz=S()
        check(self.rt.nvrtcGetPTXSize(pr,byref(sz)))
        buf=C.create_string_buffer(sz.value)
        check(self.rt.nvrtcGetPTX(pr,buf))
        check(self.rt.nvrtcDestroyProgram(byref(pr)))
        mod=P()
        check(self.d.cuModuleLoadData(byref(mod),buf))
        self.func={}
        for name in ('pack','permute','convert','update','scatter','specht','sparse_left'):
            f=P()
            check(self.d.cuModuleGetFunction(byref(f),mod,name.encode()))
            self.func[name]=f
        self.used=[]
        self.times={}
    def launch(self,name,size,*args):
        params=[a if isinstance(a,P) else I(int(a)) for a in args]
        buf=(P*len(params))(*(C.addressof(a) for a in params))
        check(self.d.cuLaunchKernel(self.func[name],(size+255)//256,1,1,256,1,1,0,None,buf,None))
    def sync(self):
        check(self.d.cuCtxSynchronize())
    def info(self):
        free,total=S(),S()
        check(self.d.cuMemGetInfo_v2(byref(free),byref(total)))
        return free.value,total.value
    def mem(self,n):
        x=P()
        check(self.d.cuMemAlloc_v2(byref(x),S(int(n))))
        self.used.append(x)
        return x
    def clear(self):
        self.sync()
        for x in self.used:
            check(self.d.cuMemFree_v2(x))
        self.used=[]
    def load(self,x,h):
        assert h.flags.c_contiguous
        check(self.d.cuMemcpyHtoD_v2(x,P(h.ctypes.data),S(h.nbytes)))
    def read(self,x,h):
        assert h.flags.c_contiguous
        check(self.d.cuMemcpyDtoH_v2(P(h.ctypes.data),x,S(h.nbytes)))
    def mm(self,m,n,k,A,lda,B,ldb,C):
        # Row-major C=A@B from column-major CUBLAS.
        check(self.blas.cublasGemmEx(self.handle,0,0,int(n),int(m),int(k),byref(I(1)),
             B,3,int(ldb),A,3,int(lda),byref(I(0)),C,10,int(n),72,99))
    def profile(self,A,block=384,record=None):
        try:
            return self._profile(A,block,record)
        finally:
            self.clear()
    def upload(self,c):
        c=np.ascontiguousarray(c)
        a=self.mem(max(c.nbytes,1))
        self.load(a,c)
        return a
    def sparse_mul(self,A,B,C,n):
        assert A.shape[1]<100000
        ia,ja,v=[self.upload(a.astype(np.int32,copy=False)) for a in (A.indptr,A.indices,A.data)]
        step=max(1,(1<<25)//n)
        for i in range(0,A.shape[0],step):
            m=min(i+step,A.shape[0])
            self.launch('sparse_left',(m-i)*n,ia,ja,v,B,n,m,i,C)
    def transfer(self,f,indices,gens,compress):
        n=len(indices)
        try:
            X=self.mem(f*n)
            Y=self.mem(f*n)
            check(self.d.cuMemsetD8_v2(X,0,S(f*n)))
            r=self.upload(indices.astype(np.int32))
            self.launch('scatter',n,X,f,n,r)
            for d,swap,c in gens:
                struct=self.upload(np.r_[d[:,0],c[:,0],swap].astype(np.int32))
                step=max(1,(1<<28)//n)
                for i in range(0,f,step):
                    m=min(i+step,f)
                    self.launch('specht',(m-i)*n,X,Y,struct,f,n,m,i)
                X,Y=Y,X
            for A in compress:
                self.sparse_mul(A,X,Y,n)
                X,Y=Y,X
            out=np.empty((compress[-1].shape[0],n),np.int8)
            self.read(X,out)
            return out
        finally:self.clear()
    def sparse_product(self,A,B):
        try:
            n=B.shape[1]
            X=self.upload(B)
            result=np.empty((A.shape[0],n),dtype=np.int8)
            Y=self.mem(result.nbytes)
            self.sparse_mul(A,X,Y,n)
            self.read(Y,result)
            return result
        finally:self.clear()
    def product(self,A,B):
        m,k=A.shape
        n=B.shape[1]
        assert k==B.shape[0] and k<=100000 and A.dtype==B.dtype==np.int8
        try:
            M,K,N=map(upward,(m,k,n))
            X=self.upload(np.pad(A,((0,M-m),(0,K-k))))
            Y=self.upload(np.pad(B,((0,K-k),(0,N-n))))
            out=np.empty((M,N),np.int8)
            chunk=min(2048,M)
            Z=self.mem(4*N*chunk)
            R=self.mem(N*chunk)
            for i in range(0,M,chunk):
                h=min(chunk,M-i)
                self.mm(h,N,K,P(X.value+i*K),K,Y,N,Z)
                self.launch('convert',h*N,Z,h*N,R)
                self.read(R,out[i:i+h])
            return out[:m,:n]
        finally:self.clear()
    def _profile(self,A,block,record):
        assert A.flags.c_contiguous and A.dtype==np.int8
        if not min(A.shape):return np.empty(0,dtype=np.int32)
        assert block<=1024 and block%32==0
        m,n=A.shape
        ld=upward(n)
        # Peak work area for output of a single update.
        chunk=max(block,min(4096,(192*1024**2//ld)//32*32))
        required=(m*ld+4*chunk*ld+block*(m+ld)+block**2+12*block)
        if required>self.info()[0]-1024**3:
            raise MemoryError(f'Matrix and workspace require {required} bytes. One GiB headroom also required.')
        X=self.mem(m*ld)
        Z=self.mem(4*chunk*ld)
        dL=self.mem(upward(m)*block)
        dB=self.mem(block*ld)
        dR=self.mem(block*block)
        js,dst,src=[self.mem(block*4) for _ in range(3)]
        for i in range(0,m,chunk):
            h=A[i:i+chunk]
            if n!=ld:h=np.pad(h,((0,0),(0,ld-n)))
            if h.min()<0 or h.max()>100:raise ValueError('Invalid modular entries')
            self.load(P(X.value+i*ld),h)
        cols=np.arange(n,dtype=np.int32)
        piv=[]
        while min(m,n):
            b=min(m,block)
            top=np.empty((b,ld),dtype=np.int8)
            self.read(X,top)
            R,J,D,S0=pivot_panel(top[:,:n],record,A.shape[0]-m)
            k=len(J)
            piv.extend(cols[J])
            if k==n or b==m:break
            below=P(X.value+b*ld)
            if k:
                kk=upward(k)
                self.load(js,J)
                self.launch('pack',(m-b)*kk,below,ld,m-b,k,kk,js,dL)
                if len(D):
                    self.load(dst,D)
                    self.load(src,S0)
                    self.launch('permute',m*len(D),X,ld,m,len(D),dst,src)
                    cols[D]=cols[S0]
                cols=cols[:n-k]
                n-=k
                ww=upward(n)
                rr=np.zeros((kk,b),dtype=np.int8)
                rr[:k]=R
                self.load(dR,rr)
                self.mm(kk,ww,b,dR,b,X,ld,Z)
                self.launch('convert',kk*ww,Z,kk*ww,dB)
                for i in range(0,m-b,chunk):
                    h=min(chunk,m-b-i)
                    self.mm(upward(h),ww,kk,P(dL.value+i*kk),kk,dB,ww,Z)
                    self.launch('update',h*ww,P(below.value+i*ld),ld,Z,ww,h)
            m-=b
            X=below
        return np.array(piv,dtype=np.int32)

single=None
def get_device():
    global single
    if single is None:single=Cuda()
    return single

def test():
    import eliminate
    dev=get_device()
    rng=np.random.default_rng(20261214)
    print("GPU memory free/total",dev.info())
    for m,n,k in [(59,68,51),(200,400,113),(733,734,567),
                  (1498,1981,684),(2048,2109,1811),(1436,1842,1542),(1297,1127,1054)]:
        X=rng.integers(101,size=(m,k)).astype(np.float32)
        Y=rng.integers(101,size=(k,n)).astype(np.float32)
        A=(X@Y).astype(np.int32)%101
        A[:,:20]=0
        A=A.astype(np.int8)
        b=128 if m<1000 else 384
        t=dev.profile(A.copy(),b)
        t0=eliminate.rank_profile(A.copy(),b)
        assert np.array_equal(t,t0),(m,n,len(t),len(t0))
        print("pivot check",A.shape,len(t))
    print('Integer GPU and host rank profiles agree.')
if __name__=='__main__':test()
