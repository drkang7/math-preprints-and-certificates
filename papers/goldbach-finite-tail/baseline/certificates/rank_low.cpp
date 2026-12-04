// Exhaustive upper certificates for the literal H3 tail. All large arrays are
// file-backed in the caller's D:\...\h3-mapped directory. No floating point.
#define NOMINMAX
#ifdef _WIN32
#include <windows.h>
#else
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
#endif
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U=std::uint64_t;
using I=std::int64_t;
using W=__int128;
using u32=std::uint32_t;
constexpr U unit=U(1)<<28, scale=1024;
constexpr u32 mod1=2013265921U, mod2=2281701377U;

#ifdef _WIN32
std::wstring scratch() {
    wchar_t dir[32768];
    DWORD len=GetCurrentDirectoryW(32768,dir);
    if(!len||len>=32768)throw std::runtime_error("missing work directory");
    std::wstring s(dir,len),suffix=L"\\h3-mapped";
    if(s.size()<=suffix.size()||s[1]!=L':'||(s[0]!=L'D'&&s[0]!=L'd')||
       s.compare(s.size()-suffix.size(),suffix.size(),suffix))
        throw std::runtime_error("run inside the dedicated h3-mapped directory on D:");
    return s;
}
template<class T> class Map {
    HANDLE file=INVALID_HANDLE_VALUE,mapping=nullptr;
    T *ptr=nullptr;
public:
    const std::size_t n;
    Map(std::size_t size,const wchar_t *tag):n(size) {
        std::wstring path=scratch()+L"\\work-"+std::to_wstring(GetCurrentProcessId())+L"-"+tag+L".dat";
        file=CreateFileW(path.c_str(),GENERIC_READ|GENERIC_WRITE,0,nullptr,CREATE_NEW,
                         FILE_ATTRIBUTE_NORMAL|FILE_FLAG_DELETE_ON_CLOSE,nullptr);
        if(file==INVALID_HANDLE_VALUE)throw std::runtime_error("cannot create distinct D: scratch file");
        const U bytes=U(n)*sizeof(T);
        LARGE_INTEGER length;length.QuadPart=bytes;
        if(!SetFilePointerEx(file,length,nullptr,FILE_BEGIN)||!SetEndOfFile(file))
            throw std::runtime_error("cannot size D: scratch file");
        mapping=CreateFileMappingW(file,nullptr,PAGE_READWRITE,DWORD(bytes>>32),DWORD(bytes),nullptr);
        if(!mapping)throw std::runtime_error("cannot map scratch file");
        ptr=static_cast<T*>(MapViewOfFile(mapping,FILE_MAP_ALL_ACCESS,0,0,bytes));
        if(!ptr)throw std::runtime_error("cannot view scratch file");
    }
    Map(const Map&)=delete; Map& operator=(const Map&)=delete;
    ~Map(){if(ptr)UnmapViewOfFile(ptr);if(mapping)CloseHandle(mapping);if(file!=INVALID_HANDLE_VALUE)CloseHandle(file);}
    T& operator[](std::size_t i){return ptr[i];}
    T const& operator[](std::size_t i) const{return ptr[i];}
    void clear(){std::fill(ptr,ptr+n,T{});}
};
#else
template<class T> class Map {
    int fd=-1;
    T* ptr=nullptr;
public:
    const std::size_t n;
    Map(std::size_t size,const wchar_t*):n(size){
        char name[]="rank-work-XXXXXX";
        fd=mkstemp(name);
        if(fd<0)throw std::runtime_error("cannot create private scratch mapping");
        if(unlink(name)<0||ftruncate(fd,static_cast<off_t>(n*sizeof(T)))<0)throw std::runtime_error("cannot initialize scratch mapping");
        void *p=mmap(nullptr,n*sizeof(T),PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);
        if(p==MAP_FAILED)throw std::runtime_error("cannot map scratch file");ptr=static_cast<T*>(p);
    }
    Map(const Map&)=delete; Map& operator=(const Map&)=delete;
    ~Map(){if(ptr)munmap(ptr,n*sizeof(T));if(fd>=0)close(fd);}
    T& operator[](std::size_t i){return ptr[i];}
    T const& operator[](std::size_t i)const{return ptr[i];}
    void clear(){std::fill(ptr,ptr+n,T{});}
};
#endif
U ceildiv(U x,U y){return (x+y-1)/y;}
u32 isqrt(u32 n){
    u32 a=0,b=1;
    while(U(b)*b<=n)b*=2;
    while(a+1<b){u32 c=(a+b)/2;if(U(c)*c<=n)a=c;else b=c;}
    return a;
}
struct Box{U lo,hi;};
Box atanhlog(U a,U b){
    U l=unit*a/b,h=ceildiv(unit*a,b);
    U l2=l*l/unit,h2=ceildiv(h*h,unit),x=l,y=h,sl=0,sh=0;
    for(U j=0;j<12;j++){
        sl+=2*x/(2*j+1);sh+=ceildiv(2*y,2*j+1);
        x=x*l2/unit;y=ceildiv(y*h2,unit);
    }
    return {sl,sh+ceildiv(3*y,25)};
}
Box logbox(u32 n){
    static const Box ln2=atanhlog(1,3);
    u32 k=0;while((U(1)<<(k+1))<=n)++k;
    U b=U(1)<<k;Box w=atanhlog(n-b,n+b);
    return {(k*ln2.lo+w.lo)*scale/unit,ceildiv((k*ln2.hi+w.hi)*scale,unit)};
}
U power(U x,U e,U m){U y=1;while(e){if(e&1)y=y*x%m;x=x*x%m;e>>=1;}return y;}
bool prime32(u32 p){if(p%2==0)return p==2;for(U k=3;k*k<=p;k+=2)if(p%k==0)return false;return p>1;}
u32 two_root(u32 p){if(!prime32(p))throw std::runtime_error("NTT modulus composite");
    for(u32 g=2;g<p;g++)if(power(g,(p-1)/2,p)==p-1)return g;
    throw std::runtime_error("no primitive 2-part");
}
void ntt(Map<u32>& a,u32 p,u32 g,bool inverse){
    const std::size_t n=a.n;
    if((p-1)%n)throw std::runtime_error("insufficient two-part of modulus");
    for(std::size_t i=1,j=0;i<n;i++){std::size_t bit=n>>1;
        for(;j&bit;bit>>=1)j^=bit;j^=bit;if(i<j)std::swap(a[i],a[j]);}
    for(std::size_t len=2;len<=n;len*=2){U root=power(g,(p-1)/len,p);
        if(inverse)root=power(root,p-2,p);
        for(std::size_t j=0;j<n;j+=len){U w=1;
            for(std::size_t k=0;k<len/2;k++){
                U x=a[j+k],y=w*a[j+k+len/2]%p;
                U plus=x+y,minus=x+p-y;
                a[j+k]=u32(plus>=p?plus-p:plus);
                a[j+k+len/2]=u32(minus>=p?minus-p:minus);
                w=w*root%p;
            }}
    }
    if(inverse){U inv=power(n,p-2,p);for(std::size_t i=0;i<n;i++)a[i]=u32(inv*a[i]%p);}
}
U crt(u32 a,u32 b){
    static const U inv=power(mod1,mod2-2,mod2);
    U dif=(U(b)+mod2-a)%mod2;return U(a)+U(mod1)*(dif*inv%mod2);
}
int run_search(int argc,char** argv){
    if(argc!=2){std::cerr<<"pass an integer upper endpoint\n";return 1;}
    const U raw=std::strtoull(argv[1],nullptr,10);
    if(raw<50002||raw>(U(1)<<27)||raw%2)throw std::runtime_error("need an even endpoint in [50002,2^27]");
    const u32 N=u32(raw);
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(),BELOW_NORMAL_PRIORITY_CLASS);
    if(!SetProcessWorkingSetSizeEx(GetCurrentProcess(),32ULL<<20,768ULL<<20,4))
        throw std::runtime_error("Windows declined the 768 MiB working-set cap");
#endif
    const u32 half=N/2;u32 len=1;while(len<N)len*=2;
    const u32 bound=isqrt(N/14)+1; // used only to check the sharper maximum below
    u32 Q=0;
    for(u32 t=14;U(t)*t*t*t<=N;t++){
        U u=t+1,top=std::min(U(N),u*u*u*u-1);Q=std::max(Q,isqrt(u32(top/t)));
    }
    if(Q>bound)throw std::runtime_error("cutoff bound");
    // File-backed buffers have distinct names, exclusive creation and deletion on close.
    Map<std::uint16_t> factor(half+1,L"factor"); Map<u32> weight(half+1,L"weights");
    factor.clear(); weight.clear();
    for(u32 p=3;U(p)*p<=N;p+=2)if(!factor[p/2])
        for(U t=U(p)*p;t<=N;t+=2*p)if(!factor[t/2])factor[t/2]=std::uint16_t(p);
    auto least=[&](u32 x)->u32{if(x%2==0)return 2;u32 a=factor[x/2];return a?a:x;};
    U maxw=0,maxwidth=0;
    for(u32 p=3;p<=N;p+=2)if(!factor[p/2]){
        Box z=logbox(p);if(z.hi>=65536||z.lo>z.hi)throw std::runtime_error("logbox");
        weight[p/2]=u32(z.lo|(z.hi<<16));maxw=std::max(maxw,z.hi);maxwidth=std::max(maxwidth,z.hi-z.lo);
    }
    if(W(half+1)*maxw*maxw>=W(mod1)*mod2)throw std::runtime_error("CRT coefficient not unique");
    if(W(maxw)*maxw*(N*(U(2)+isqrt(Q))+Q)>=(W(1)<<62))
        throw std::runtime_error("signed interval accumulator needs a tighter bound");
    Map<u32> x(len,L"x"),y(len,L"y"),res(half+1,L"residue1");
    for(u32 mod:{mod1,mod2}){
        const u32 root=two_root(mod); x.clear();y.clear();
        for(u32 p=3;p<=N;p+=2)if(!factor[p/2]){
            u32 lo=weight[p/2]&65535;x[(p-1)/2]=lo;
            for(U t=p;t<=N;t*=p)y[(t-1)/2]=lo;
        }
        ntt(x,mod,root,false);ntt(y,mod,root,false);
        for(u32 i=0;i<len;i++)x[i]=u32(U(x[i])*y[i]%mod);
        ntt(x,mod,root,true);
        if(mod==mod1)for(u32 i=0;i<half;i++)res[i]=x[i];
        std::cout<<"verified modulus "<<mod<<" length "<<len<<std::endl;
    }
    std::vector<int> mu(Q+1,1);std::vector<Box> dl(Q+1);
    std::vector<u32> mods;
    std::vector<std::vector<I>> al(Q+1),ah(Q+1);
    std::vector<std::vector<char>> units(Q+1);
    for(u32 d=2;d<=Q;d++){
        u32 p=least(d),m=d/p;mu[d]=m%p==0?0:-mu[m];
        if(!(d&1)||!mu[d])continue;dl[d]=logbox(d);mods.push_back(d);
        al[d].resize(d);ah[d].resize(d);units[d].resize(d);
        for(u32 z=0;z<d;z++)units[d][z]=std::gcd(d,z)==1;
    }
    I best=0,excluded_best=0;u32 arg=1,excluded_arg=1,checked=0,unresolved=0,contenders=0;
    u32 t=1,D=1;
    for(u32 n=3;n<=N;n++){
        if(n&1){u32 word=weight[n/2];if(word)for(u32 d:mods){
            u32 r=n%d;al[d][r]+=word&65535;ah[d][r]+=word>>16;}continue;}
        while(U(t+1)*(t+1)*(t+1)*(t+1)<=n){++t;D=isqrt(n/t);}
        while(U(D+1)*(D+1)*t<=n)++D;
        if(n<=50000)continue;
        I upper=0;
        for(u32 d:mods){if(d>D)break;u32 r=n%d;if(!units[d][r])continue;
            upper+=mu[d]<0?I(dl[d].hi)*ah[d][r]:-I(dl[d].lo)*al[d][r];}
        I lost=0;u32 m=n;
        while(m>1){
            u32 p=least(m);while(m%p==0)m/=p;if(p==2)continue;
            u32 word=weight[p/2];I lw=word&65535,hw=word>>16;
            u32 comp=n-p,val=comp;while(val%p==0)val/=p;
            if(val==1)lost+=lw*lw;
            std::vector<u32> divs{1};
            for(u32 z=n/p-1;z>1;){
                u32 l=least(z);while(z%l==0)z/=l;
                if(l>D||n%l==0)continue;
                std::size_t original=divs.size();
                for(std::size_t j=0;j<original;j++)if(divs[j]<=D/l)divs.push_back(divs[j]*l);
            }
            for(std::size_t j=1;j<divs.size();j++){
                u32 d=divs[j];upper-=mu[d]<0?I(dl[d].hi)*hw:-I(dl[d].lo)*lw;}
        }
        u32 idx=n/2-1;
        I rlo=I(crt(res[idx],x[idx]))-lost;
        if(rlo<0)throw std::runtime_error("negative exact rounded convolution after exclusions");
        I tail=upper-rlo;
        if(W(5)*tail>=W(2)*n*scale*scale){
            std::cout<<"contender "<<n<<' '<<tail<<' '<<U(n)*scale*scale<<'\n';++contenders;
        }else if(W(tail)*excluded_arg>W(excluded_best)*n){excluded_arg=n;excluded_best=tail;}
        if(W(2)*tail>W(n)*scale*scale){
            if(unresolved<20)std::cout<<"inconclusive "<<n<<" "<<tail<<std::endl;
            ++unresolved;
        }
        if(W(tail)*arg>W(best)*n){arg=n;best=tail;}
        ++checked;
    }
    std::cout<<"checked "<<checked<<" even n in [50002,"<<N<<"], max cutoff "<<Q
             <<", scale "<<scale<<", peak certified upper "<<best<<"/"<<U(arg)*scale*scale
             <<" at "<<arg<<", inconclusive "<<unresolved<<", largest prime rounding width "<<maxwidth<<std::endl;
    std::cout<<"number of upper-bound contenders at 2/5: "<<contenders<<"; excluded upper maximum "<<excluded_best<<'/'<<U(excluded_arg)*scale*scale<<" at "<<excluded_arg<<std::endl;
    return unresolved?2:0;
}
int main(int argc,char** argv){
    try{return run_search(argc,argv);}
    catch(std::exception const& e){std::cerr<<e.what()<<'\n';return 1;}
}

