// Exact multiset counts of the (k not 1 or 4) rows for six mutually unjoined triangles.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>
using Word=std::uint64_t;
using Perm=std::array<int,64>;
using Counts=std::array<int,7>;
struct Half { Word word; int first,last; };
using Buckets=std::vector<std::vector<Half>>;
const int N=4374;
std::vector<int> med,high;
std::vector<Perm> perms;
std::array<Counts,64> inc;
std::array<int,64> weight;
std::map<int,Buckets> cache;

int encode(Counts z) {
    int a=z[6]%6;
    for(int i=5;i>=0;--i)a=3*a+z[i]%3;
    return a;
}
Counts decode(int a){
    Counts v{};
    for(int i=0;i<6;i++){v[i]=a%3;a/=3;}v[6]=a;
    return v;
}
Counts add(Counts a,const Counts& b){
    for(int i=0;i<7;i++)a[i]+=b[i];return a;
}
int complement(const Counts& a,const Counts& b) {
    Counts c{};
    for(int i=0;i<7;i++){
        int mod=i==6?6:3;
        c[i]=(mod-(a[i]+b[i])%mod)%mod;
    }
    return encode(c);
}
void copy_words(Word packed,int len,std::vector<int>& v){
    size_t offset=v.size();v.resize(offset+len);
    for(int i=len-1;i>=0;i--){v[offset+i]=int(packed&63);packed>>=6;}
}
const Buckets& halves(int len){
    auto it=cache.find(len);if(it!=cache.end())return it->second;
    auto& groups=cache[len];groups.resize(N);
    std::function<void(int,int,Word,int,Counts)> visit=[&](int depth,int start,Word w,int first,Counts sum){
        if(depth==len){groups[encode(sum)].push_back({w,first,depth?int(w&63):-1});return;}
        for(int z=start;z<int(med.size());z++)
            visit(depth+1,z,(w<<6)|med[z],depth?first:med[z],add(sum,inc[med[z]]));
    };
    visit(0,0,0,64,Counts{});return groups;
}
bool finish(const std::vector<int>& exc,std::vector<int>& words){
    Counts a{};std::array<int,6> n{};int c[6][6]{};
    for(int s:exc){
        a=add(a,inc[s]);
        for(int i=0;i<6;i++)if((s>>i)&1){
            n[i]++;for(int j=0;j<i;j++)if((s>>j)&1)c[i][j]++;
        }
    }
    if(a[6]%6)throw std::logic_error("pair residue");
    words=exc;
    for(int i=0;i<6;i++){
        if(a[i]%3)throw std::logic_error("point residue");
        int z=2-n[i]+a[i]/3;if(z<0)return false;
        words.insert(words.end(),z,1<<i);
        for(int j=0;j<i;j++){
            z=1-a[6]/6+(a[i]+a[j])/3-c[i][j];if(z<0)return false;
            words.insert(words.end(),z,63^(1<<i)^(1<<j));
        }
    }
    if(words.size()!=27)return false;
    std::sort(words.begin(),words.end());return true;
}
void group(int block,int n6,const std::vector<int>& highsel,std::ofstream& file,
           std::uint64_t& all,std::uint64_t& distinct){
    std::vector<int> fixed=highsel;fixed.insert(fixed.end(),n6,63);
    std::vector<const Perm*> stab;
    for(auto& p:perms){
        std::vector<int> t;for(int s:fixed)t.push_back(p[s]);std::sort(t.begin(),t.end());
        if(t<fixed)return;if(t==fixed)stab.push_back(&p);
    }
    int n=2*block+n6,left=n/2,right=n-left;
    if(n>10)throw std::runtime_error("packed strategy currently handles at most ten medium rows");
    Counts h{};for(int s:fixed)h=add(h,inc[s]);
    auto& first=halves(left);auto& last=halves(right);std::unordered_set<Word> seen;
    std::uint64_t this_count=0;
    std::vector<int> exc,word,medium,permuted;
    for(int j=0;j<N;j++)for(auto u:first[j])for(auto v:last[complement(h,decode(j))]){
        if(u.last>v.first)continue;
        Word key=(u.word<<(6*right))|v.word;if(seen.count(key))continue;
        medium.clear();copy_words(u.word,left,medium);copy_words(v.word,right,medium);
        exc=fixed;exc.insert(exc.end(),medium.begin(),medium.end());
        if(!finish(exc,word))continue;
        std::uint64_t size=0;
        for(auto ptr:stab){
            permuted.clear();for(int z:medium)permuted.push_back((*ptr)[z]);std::sort(permuted.begin(),permuted.end());
            Word k=0;for(int z:permuted)k=(k<<6)|z;
            size+=seen.insert(k).second;
        }
        all+=size*720/stab.size();distinct++;this_count++;
        if(file){for(size_t i=0;i<word.size();i++)file<<(i?" ":"")<<word[i];file<<'\n';}
    }
    std::cout<<"group";for(int i:fixed)std::cout<<" "<<i;
    std::cout<<" profiles "<<this_count<<" global "<<distinct<<" "<<all<<std::endl;
}
int main(int argc,char** argv){
    int block=argc>1?std::stoi(argv[1]):3;if(block<0||block>4)return 2;
    std::ofstream file;if(argc>2)file.open(argv[2]);if(argc>2&&!file)return 3;
    for(int w=0;w<64;w++){
        int k=0;for(int i=0;i<6;i++)k+=(w>>i)&1;weight[w]=k;
        if(k==2||k==3)med.push_back(w);if(k==0||k==5)high.push_back(w);
        for(int i=0;i<6;i++)if((w>>i)&1)inc[w][i]=k-1;
        inc[w][6]=k*(k-1)/2;
    }
    std::array<int,6> ids={0,1,2,3,4,5};
    do{
        Perm p{};for(int s=0;s<64;s++)for(int i=0;i<6;i++)if((s>>i)&1)p[s]|=1<<ids[i];
        perms.push_back(p);
    }while(std::next_permutation(ids.begin(),ids.end()));
    std::uint64_t all=0,distinct=0;
    for(int n6=0;n6<=block/2;n6++){
        std::vector<int> a;int size=block-2*n6;
        std::function<void(int)> visit=[&](int k){
            if(int(a.size())==size){group(block,n6,a,file,all,distinct);return;}
            for(int j=k;j<int(high.size());j++){a.push_back(high[j]);visit(j);a.pop_back();}
        };visit(0);
    }
    std::cout<<"FINAL support "<<3*block<<" labeled "<<all<<" orbits "<<distinct<<"\n";
}
