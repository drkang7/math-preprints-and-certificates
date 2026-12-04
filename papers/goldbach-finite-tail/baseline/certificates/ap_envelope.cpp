#include "prime_table.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using I=std::int64_t;using W=__int128;using U=std::uint64_t;
constexpr I Q=1024,FQ=I(1)<<32;
struct Band{int a,b,d;std::vector<I> ea,eb,main;};
int rt(I x){int y=std::sqrt((long double)x);while((I)(y+1)*(y+1)<=x)++y;while((I)y*y>x)--y;return y;}
int cut(int n){return rt(n/rt(rt(n)));}
I up(I a,I b){return (a+b-1)/b;}
struct Grid{
    std::vector<I> g;I B;
    Grid(const char *path){std::ifstream f(path);int k;f>>k>>B;if(k!=4096||B!=(I(1)<<34))throw std::runtime_error("grid header");g.resize(k+1);for(auto&v:g)f>>v;if(!f)throw std::runtime_error("grid body");}
    std::pair<I,I> raw(int n)const{int e=31-__builtin_clz((unsigned)n);int t=1<<e;int j=(I)(n-t)*4096/t;return {e*g[4096]+g[j],e*(g[4096]+2)+g[j+1]+2};}
    int lo(int n)const{return raw(n).first*Q/B;}
};
int main(int argc,char**argv){
    if(argc!=5&&argc!=6)return 1;int first=std::stoi(argv[1]),last=std::stoi(argv[2]),sub=std::stoi(argv[3]),wheel=argc==6?std::stoi(argv[5]):1;
    if(first<1006||first%2||last%2||last<first||last>1000000000||sub<20)return 2;
    Grid grid(argv[4]);auto start=std::chrono::steady_clock::now();
    std::vector<Band> bands;int largest=0;
    if(wheel<1||wheel>1155||wheel%2==0)return 2;
    for(int a=first;a<=last;){int b=(int)std::min<I>(last,(I)a+std::max(2,a/sub));b-=b%2;int d=rt(b/rt(rt(a)));bands.push_back({a,b,d,std::vector<I>(wheel),std::vector<I>(wheel),std::vector<I>(wheel,INT64_MIN)});largest=std::max(largest,d);a=b+2;}
    std::vector<int> phi(largest+1),mu(largest+1,1);std::iota(phi.begin(),phi.end(),0);
    for(int p=2;p<=largest;p++)if(phi[p]==p){for(int x=p;x<=largest;x+=p){phi[x]-=phi[x]/p;mu[x]=-mu[x];}for(int x=p*p;x<=largest;x+=p*p)mu[x]=0;}
    std::vector<I>w(largest+1);
    for(int d=3;d<=largest;d+=2)if(mu[d]){auto u=grid.raw(d);w[d]=mu[d]<0?up(u.second,4*phi[d]):-(u.first/(4*phi[d]));}
    I maxgap=INT64_MIN;int gapn=0;unsigned bi=0;
    for(int n=first;n<=last;){
        int t=rt(rt(n)),d=cut(n);I edge=std::min<I>({last,(I)(t+1)*(t+1)*(t+1)*(t+1)-1,(I)t*(d+1)*(d+1)-1});edge-=edge%2;
        int half=n/2,len=(edge-n)/2+1;
        std::vector<I> f(len,std::accumulate(w.begin(),w.begin()+d+1,I(0))),s(len,FQ*33/25);
        for(int r=3;r<=d;r+=2){if(!mu[r])continue;I z=0;for(int k=r;k<=d;k+=2*r)z+=w[k];z*=mu[r];int h=(r-half%r)%r;
            for(int i=h;i<len;i+=r)f[i]+=z;
            if(phi[r]==r-1)for(int i=h;i<len;i+=r)s[i]=s[i]*(r-1)/(r-2);
        }
        for(int i=0;i<len;i++){
            int cur=2*(half+i);while(cur>bands[bi].b)++bi;
            I gap=f[i]-s[i];I& by=bands[bi].main[cur%wheel];if(gap>by)by=gap;
            if(gap>maxgap){maxgap=gap;gapn=cur;}
        }
        n=edge+2;
    }
    std::cout<<"range "<<first<<' '<<last<<" bands "<<bands.size()<<" wheel "<<wheel<<" maxD "<<largest<<" certified main-excess cap "<<maxgap<<'/'<<FQ<<" at "<<gapn<<std::endl;
    PrimeTable pt(last);const auto&prime=pt.primes;
    std::vector<std::uint16_t> logw(prime.size());for(unsigned i=1;i<prime.size();i++)logw[i]=grid.lo(prime[i]);
    for(int d=3;d<=largest;d+=2){
        if(!mu[d])continue;
        std::vector<I>sums(d);std::vector<int>counts(d),good,res;
        int g=std::gcd(d,wheel);std::vector<I> extrem(g);
        for(int r=1;r<d;r++)if(std::gcd(r,d)==1){good.push_back(r);res.push_back(r%g);}
        int lg=grid.lo(d)+2;
        unsigned ptr=1;U reciprocal=(U(1)<<32)/d;
        auto pump=[&](int x){while(ptr<prime.size()&&prime[ptr]<=x){int p=prime[ptr];int r=p-((p*reciprocal)>>32)*d;if(r>=d)r-=d;sums[r]+=logw[ptr];counts[r]++;ptr++;}};
        for(auto&band:bands){
            if(d>band.d)continue;
            pump(band.a);
            if(mu[d]>0){std::fill(extrem.begin(),extrem.end(),INT64_MAX);for(unsigned h=0;h<good.size();h++)extrem[res[h]]=std::min(extrem[res[h]],sums[good[h]]);}
            pump(band.b);
            if(mu[d]<0){std::fill(extrem.begin(),extrem.end(),-1);for(unsigned h=0;h<good.size();h++){int r=good[h];extrem[res[h]]=std::max(extrem[res[h]],sums[r]+2*(I)counts[r]);}}
            for(int r=0;r<g;r++){
                I x=extrem[r];if(x<0||x==INT64_MAX)continue;
                I u=mu[d]<0 ? std::max<I>(0,x-(I)band.a*Q/phi[d]) : std::max<I>(0,up((I)band.a*Q,phi[d])-x);
                I v=mu[d]<0 ? std::max<I>(0,x-(I)band.b*Q/phi[d]) : std::max<I>(0,up((I)band.b*Q,phi[d])-x);
                for(int c=r;c<wheel;c+=g){band.ea[c]+=u*lg;band.eb[c]+=v*lg;}
            }
        }
        if(d%251==0)std::cerr<<"d="<<d<<" seconds="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
    }
    I apmax=-1,boundmax=INT64_MIN;int apa=0,apb=0,totala=0,totalb=0,totalr=0;
    for(auto&band:bands){
        I omitted=(I)band.d*(grid.lo(band.d)+2)*(grid.lo(band.b)+2);
        I den=(I)band.a*Q*Q;
        for(int c=0;c<wheel;c++)if(band.main[c]!=INT64_MIN){
            W v=(W)(std::max(band.ea[c],band.eb[c])+omitted)*FQ;I bound=(I)((v+den-1)/den);
            if(bound>apmax){apmax=bound;apa=band.a;apb=band.b;}
            if(bound+band.main[c]>boundmax){boundmax=bound+band.main[c];totala=band.a;totalb=band.b;totalr=c;}
        }
    }
    std::cout<<"certified upper AP and conductor correction "<<apmax<<'/'<<FQ<<" at "<<apa<<' '<<apb<<std::endl;
    std::cout<<"uniform upper bound for S_D(n)/n - singular(n): "<<boundmax<<'/'<<FQ<<" at "<<totala<<' '<<totalb<<" residue "<<totalr<<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
}
