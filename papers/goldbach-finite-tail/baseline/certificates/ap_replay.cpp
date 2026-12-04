#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

// An independent AP majorant: twice the logarithm precision, a new band grid,
// termwise endpoint maxima, segmented prime gaps, and incremental residues.
using I=std::int64_t;using W=__int128;
constexpr I Q=2048,UNIT=I(1)<<32;constexpr int wheel=105;
int root(I x){int a=0,b=1;while((I)b*b<=x)b*=2;while(b-a>1){int m=(a+b)/2;if((I)m*m<=x)a=m;else b=m;}return a;}
I ceildiv(I x,I y){return (x+y-1)/y;}
struct Log{
    std::vector<std::vector<int>> w;
    explicit Log(const char* name):w(31,std::vector<int>(4096)){
        std::ifstream f(name);int k;I b;f>>k>>b;if(k!=4096||b!=(I(1)<<34))throw std::runtime_error("grid");
        std::vector<I> g(k+1);for(auto&x:g)f>>x;if(!f)throw std::runtime_error("grid ended");
        for(int e=0;e<31;e++)for(int j=0;j<k;j++)w[e][j]=(e*g[k]+g[j])/(b/Q);
    }
    int lower(int p)const{int e=31-__builtin_clz((unsigned)p);return w[e][(I)(p-(1<<e))*4096/(1<<e)];}
};
struct Prime{std::uint16_t gap,w;};
std::vector<Prime> segmented(int end,const Log& log){
    int base=root(end);std::vector<char> z(base+1);std::vector<int> ps;
    for(int p=3;p<=base;p+=2)if(!z[p]){ps.push_back(p);for(I j=(I)p*p;j<=base;j+=2*p)z[j]=1;}
    std::vector<Prime> out;out.reserve((size_t)end/(std::log((double)end)-1.5));int prev=1;
    constexpr int size=1<<18;
    for(int a=3;a<=end;){int b=(int)std::min<I>(end,(I)a+2*size-2);if(!(b&1))--b;
        std::vector<char> marked((b-a)/2+1);
        for(int p:ps){I i=std::max<I>((I)p*p,ceildiv(a,p)*p);if(!(i&1))i+=p;for(;i<=b;i+=2*p)marked[(i-a)/2]=1;}
        for(int p=a;p<=b;p+=2)if(!marked[(p-a)/2]){int gap=p-prev;int v=log.lower(p);if(gap>65535||v>65535)throw std::runtime_error("compressed prime width");out.push_back({(std::uint16_t)gap,(std::uint16_t)v});prev=p;}
        a=b+2;
    }return out;
}
struct Band{int a,b,d;std::vector<I> charge;};
int main(int argc,char**argv){
    if(argc!=4)return 1;int begin=std::stoi(argv[1]),end=std::stoi(argv[2]);if(begin%2||end%2||begin<1006||begin>end||end>1000000000)return 2;
    Log lg(argv[3]);auto primes=segmented(end,lg);std::vector<Band> bands;int maxd=0;
    for(int a=begin;a<=end;){int b=std::min(end,a+std::max(2,a/8192));b-=b%2;int d=root(b/root(root(a)));bands.push_back({a,b,d,std::vector<I>(wheel)});maxd=std::max(maxd,d);a=b+2;}
    for(int d=3;d<=maxd;d+=2){
        int m=d,mu=1,phi=d;
        for(int p=3;p<=m;p+=2)if(m%p==0){m/=p;phi=phi/p*(p-1);mu=-mu;if(m%p==0){mu=0;break;}}
        if(!mu)continue;
        int g=std::gcd(d,wheel);std::vector<I> cum(d);std::vector<int> hits(d);std::vector<std::vector<int>> cls(g);
        for(int a=1;a<d;a++)if(std::gcd(a,d)==1)cls[a%g].push_back(a);
        size_t idx=0;int p=1,r=1;
        auto pump=[&](int X){while(idx<primes.size()){
            const auto v=primes[idx];if(p+v.gap>X)break;p+=v.gap;r+=v.gap;while(r>=d)r-=d;cum[r]+=v.w;hits[r]++;idx++;
        }};
        std::vector<I> term(g);int lw=lg.lower(d)+2;
        for(auto& band:bands){
            if(band.d<d)continue;pump(band.a);
            if(mu>0)for(int c=0;c<g;c++)if(!cls[c].empty()){
                I best=INT64_MAX;for(int a:cls[c])best=std::min(best,cum[a]);term[c]=std::max<I>(0,ceildiv((I)band.b*Q,phi)-best);
            }
            pump(band.b);
            if(mu<0)for(int c=0;c<g;c++)if(!cls[c].empty()){
                I best=0;for(int a:cls[c])best=std::max(best,cum[a]+2*(I)hits[a]);term[c]=std::max<I>(0,best-(I)band.a*Q/phi);
            }
            for(int c=0;c<g;c++)if(!cls[c].empty())for(int h=c;h<wheel;h+=g)band.charge[h]+=term[c]*lw;
        }
        if(d%353==0)std::cerr<<"modulus "<<d<<std::endl;
    }
    I max=0;int left=0,residue=0;
    for(auto&band:bands){I lost=(I)band.d*(lg.lower(band.d)+2)*(lg.lower(band.b)+2);for(int c=0;c<wheel;c++){
        I den=(I)band.a*Q*Q;W num=(W)(lost+band.charge[c])*UNIT;I bound=(I)((num+den-1)/den);
        if(bound>max){max=bound;left=band.a;residue=c;}
    }}
    std::cout<<"independent upper bound on S_D(n)/n - F_n(D), "<<begin<<".."<<end<<", odd primes "<<primes.size()<<", bands "<<bands.size()<<", worst "<<max<<'/'<<UNIT<<" at "<<left<<" residue "<<residue<<std::endl;
    if(15*max>=UNIT)throw std::runtime_error("one-fifteenth not proved");
}
