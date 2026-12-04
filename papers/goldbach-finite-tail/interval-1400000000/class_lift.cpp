#include "prime_table.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using I=std::int64_t;using Wide=__int128;using U=std::uint32_t;using U64=std::uint64_t;
namespace fs=std::filesystem;
#ifndef GOLD_FIELD
#define GOLD_FIELD 1
#endif
constexpr U64 M1=3489660929ULL, M2=2013265921ULL;
constexpr U64 MOD=GOLD_FIELD==1 ? M1 : M2;
constexpr U GENERATOR=GOLD_FIELD==1 ? 3 : 31;
std::ifstream first_reader;
std::ofstream first_writer;
constexpr I FQ=I(1)<<32;
U add(U a,U b){U64 x=(U64)a+b;return (U)(x>=MOD?x-MOD:x);}
U sub(U a,U b){return (U)(a>=b?a-b:(U64)a+MOD-b);}
U mul(U a,U b){return (U)((U64)a*b%MOD);}
U power(U a,U64 k){U ans=1;for(;k;k>>=1){if(k&1)ans=mul(ans,a);a=mul(a,a);}return ans;}
I ceildiv(I x,I y){return (x+y-1)/y;}
int rt(I n){int r=std::sqrt((long double)n);while((I)(r+1)*(r+1)<=n)++r;while((I)r*r>n)--r;return r;}
int cutoff(int n){return rt(n/rt(rt(n)));}
std::string show(Wide x){if(x<0)return "-"+show(-x);std::string s;do{s.push_back('0'+x%10);x/=10;}while(x);std::reverse(s.begin(),s.end());return s;}

struct Logs{
 std::vector<I>g;I B;
 explicit Logs(const char*path){std::ifstream f(path);int k;f>>k>>B;if(k!=4096||B!=(I(1)<<34))throw std::runtime_error("log-grid header");g.resize(k+1);for(auto&z:g)f>>z;if(!f)throw std::runtime_error("log-grid body");}
 std::pair<I,I> raw(int v)const{int e=31-__builtin_clz((unsigned)v),b=1<<e;int i=(I)(v-b)*4096/b;return {e*g[4096]+g[i],e*(g[4096]+2)+g[i+1]+2};}
 int lower(int v)const{return raw(v).first/B;}
};

struct Transform{
 int N;std::vector<U> fw,iv;
 explicit Transform(int n):N(n),fw(n/2),iv(n/2){
    if((MOD-1)%N)throw std::runtime_error("unsupported transform size");
    for(U64 p=2;p*p<=MOD;p++)if(MOD%p==0)throw std::runtime_error("modulus is composite");
    U root=power(GENERATOR,(MOD-1)/N);if(power(root,N/2)!=MOD-1)throw std::runtime_error("wrong root order");
    fw[0]=iv[0]=1;U back=power(root,MOD-2);
    for(int i=1;i<N/2;i++){fw[i]=mul(fw[i-1],root);iv[i]=mul(iv[i-1],back);}
 }
 void forward(std::vector<U>&a)const{
    for(int h=N/2;h;h/=2){int step=N/(2*h);for(int i=0;i<N;i+=2*h)for(int j=0;j<h;j++){
       U x=a[i+j],y=a[i+j+h];a[i+j]=add(x,y);a[i+j+h]=mul(sub(x,y),fw[j*step]);
    }}
 }
 void backward(std::vector<U>&a)const{
    for(int h=1;h<N;h*=2){int step=N/(2*h);for(int i=0;i<N;i+=2*h)for(int j=0;j<h;j++){
       U x=a[i+j],y=mul(a[i+j+h],iv[j*step]);a[i+j]=add(x,y);a[i+j+h]=sub(x,y);
    }}U sc=power(N,MOD-2);for(auto&v:a)v=mul(v,sc);
 }
};

struct Comparison{
 const Logs &logs;const PrimeTable &prime;int offset,lo,hi;std::vector<int> mu,phi;std::vector<I>w;
 I count=0;int failures=0,worstn=0;Wide worst=0;
 Comparison(const Logs& lg,const PrimeTable& pt,int of,int a,int b):logs(lg),prime(pt),offset(of),lo(a),hi(b){
    int d=rt(hi/rt(rt(lo)))+3;mu.assign(d+1,1);phi.resize(d+1);w.resize(d+1);std::iota(phi.begin(),phi.end(),0);
    for(int p=2;p<=d;p++)if(phi[p]==p){for(int z=p;z<=d;z+=p){phi[z]-=phi[z]/p;mu[z]=-mu[z];}for(int z=p*p;z<=d;z+=p*p)mu[z]=0;}
    for(int z=3;z<=d;z+=2)if(mu[z]){auto u=lg.raw(z);w[z]=mu[z]<0?ceildiv(u.second,4*phi[z]):-(u.first/(4*phi[z]));}
 }
 void check(I blockstart,const std::vector<U>&v,const std::vector<U>&carry,int B){
    I a=std::max<I>(blockstart,ceildiv((I)lo-offset,6)),b=std::min<I>(blockstart+B-1,((I)hi-offset)/6);
    while(a<=b){
       int n=(int)(6*a+offset),t=rt(rt(n)),D=cutoff(n);
       I endn=std::min<I>({6*b+offset,(I)(t+1)*(t+1)*(t+1)*(t+1)-1,(I)t*(D+1)*(D+1)-1});I end=(endn-offset)/6;
       std::vector<I> F(end-a+1,std::accumulate(w.begin(),w.begin()+D+1,I(0)));
       for(int r=3;r<=D;r+=2){if(!mu[r])continue;int g=std::gcd(6,r);if(offset%g)continue;I c=0;for(int j=r;j<=D;j+=2*r)c+=w[j];c*=mu[r];
           int period=r/g,unit=6/g,x=offset/g,k=0;while((k*period-x)%unit!=0)++k;I m0=((I)k*period-x)/unit;
           I start=(m0-a)%period;if(start<0)start+=period;for(I i=start;i<(I)F.size();i+=period)F[i]+=c;
       }
       for(I i=a;i<=end;i++){
           int n1=(int)(6*i+offset),j=(int)(i-blockstart);I gold=add(v[j],carry[j]);int p=n1/2;
           if(offset==6){
               if(GOLD_FIELD==1){
                   const U residue=static_cast<U>(gold);
                   first_writer.write(reinterpret_cast<const char*>(&residue),sizeof(residue));
                   if(!first_writer)throw std::runtime_error("first residue write");
                   ++count;
                   continue;
               }
               U first=0;
               first_reader.read(reinterpret_cast<char*>(&first),sizeof(first));
               if(!first_reader)throw std::runtime_error("first residue read");
               static const U inverse=power(static_cast<U>(M1%M2),M2-2);
               const U difference=static_cast<U>((gold+M2-(first%M2))%M2);
               const U lift=mul(difference,inverse);
               const U64 coefficient=first+M1*lift;
               if(coefficient>static_cast<U64>(n1+1)*31*31)
                   throw std::runtime_error("CRT lift exceeds proven support bound");
               gold=static_cast<I>(2*coefficient);
           } else {
               I diagonal=0;
               if(p%6==offset/2 && prime.is_prime(p)){
                   const I w=logs.lower(p);
                   diagonal=w*w;
               }
               // A square polynomial has off-diagonal terms in pairs.
               if((gold&1)!=(diagonal&1))gold+=static_cast<I>(M1);
               gold-=diagonal;
           }
           // The previously verified AP envelope gives S_D(n)/n <= F(n) + 1/15.
           Wide margin=(Wide)30*FQ*gold-(Wide)(30*F[i-a]-13*FQ)*n1;
           if(!worstn||margin*worstn<worst*n1){worstn=n1;worst=margin;}
           if(margin<0){if(failures<100)std::cout<<"unresolved "<<n1<<' '<<gold<<' '<<F[i-a]<<'\n';++failures;}++count;
       }
       a=end+1;
    }
 }
};

int main(int argc,char**argv){
 if(argc!=8)return 1;int first=std::stoi(argv[1]),last=std::stoi(argv[2]),r=std::stoi(argv[3]),exp=std::stoi(argv[4]);
 if(first<134217729||last<first||last>2000000000||(r!=0&&r!=1&&r!=5)||exp<12||exp>25)return 2;
 if(r==0){
    if(GOLD_FIELD==1) first_writer.open(argv[7],std::ios::binary|std::ios::trunc);
    else first_reader.open(argv[7],std::ios::binary);
    if((GOLD_FIELD==1&&!first_writer)||(GOLD_FIELD==2&&!first_reader))
       throw std::runtime_error("cannot open mixed-class coefficient stream");
 } else if(GOLD_FIELD!=1) return 2;
 fs::path dir=fs::absolute(argv[6]);fs::create_directories(dir);auto tick=std::chrono::steady_clock::now();
 auto path=[&](int residue,int i){return dir/("class"+std::to_string(r)+"-r"+std::to_string(residue)+"-"+std::to_string(first)+"-"+std::to_string(last)+"-"+std::to_string(exp)+"-"+std::to_string(i)+".ntt");};
 int off=r?2*r:6;std::vector<int> parts=r?std::vector<int>{r}:std::vector<int>{1,5};
 int B=1<<exp,N=2*B,top=(last-parts.front())/6,num=top/B+1;int maxout=((last-off)/6)/B;
 for(int q:parts)for(int i=0;i<num;i++)if(fs::exists(path(q,i)))throw std::runtime_error("existing transform file");
 Logs logs(argv[5]);PrimeTable prime(last,false);Transform tr(N);std::vector<U> a(N),carry(B);
 for(int q:parts)for(int block=0;block<num;block++){
    std::fill(a.begin(),a.end(),0);for(int j=0;j<B;j++){I i=(I)block*B+j,p=6*i+q;if(p>last)break;if(prime.is_prime((int)p))a[j]=logs.lower((int)p);}
    tr.forward(a);std::ofstream file(path(q,block),std::ios::binary);file.write((char*)a.data(),N*sizeof(U));if(!file)throw std::runtime_error("writing transform");
 }
 Comparison comp(logs,prime,off,first,last);
 constexpr int chunk=1<<17;std::vector<U>x(chunk),y(chunk);
 for(int out=0;out<=maxout;out++){
    std::fill(a.begin(),a.end(),0);
    for(int i=0;i<=(r?out/2:out);i++){
       int j=out-i;bool same=r&&i==j;std::ifstream fi(path(parts.front(),i),std::ios::binary),fj;if(!same)fj.open(path(parts.back(),j),std::ios::binary);
       for(int pos=0;pos<N;pos+=chunk){int h=std::min(chunk,N-pos);fi.read((char*)x.data(),h*sizeof(U));if(!same)fj.read((char*)y.data(),h*sizeof(U));
           for(int k=0;k<h;k++){U z=mul(x[k],same?x[k]:y[k]);if(r&&!same)z=add(z,z);a[pos+k]=add(a[pos+k],z);}
       }
       if(!fi||(!same&&!fj))throw std::runtime_error("reading transform");
    }
    tr.backward(a);comp.check((I)out*B,a,carry,B);
    std::copy(a.begin()+B,a.end(),carry.begin());
    std::cout<<"block "<<out+1<<'/'<<maxout+1<<" checked "<<comp.count<<" unresolved "<<comp.failures<<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-tick).count()<<std::endl;
 }
 for(int q:parts)for(int i=0;i<num;i++)fs::remove(path(q,i));
 if(r==0 && GOLD_FIELD==1){
     first_writer.close();
     if(!first_writer)throw std::runtime_error("first residue close");
     std::cout<<"stored mixed residues "<<comp.count<<std::endl;
     return 0;
 }
 if(r==0 && GOLD_FIELD==2 && first_reader.peek()!=std::char_traits<char>::eof())
     throw std::runtime_error("surplus first residues");
 std::cout<<"covered n in ["<<first<<','<<last<<"] congruent "<<off%6<<" mod 6, count "<<comp.count<<", unresolved "<<comp.failures<<", minimum slack "<<show(comp.worst)<<'/'<<show((Wide)30*FQ*comp.worstn)<<" at "<<comp.worstn<<std::endl;
 return comp.failures?3:0;
}
