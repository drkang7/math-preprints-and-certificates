// Enumerate all six-column binary frequency tables at the empty triangle graph.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using Word=std::uint64_t;
using Table=std::string;
using Set=std::unordered_map<Table,int>;
using Point=std::array<int,7>;
struct Perm {std::array<int,6> p;std::array<int,64> old;};
std::array<std::map<int,Perm>,7> pp;
std::array<int,64> weights;
std::array<int,7> fact={1,1,2,6,24,120,720};
int code(const std::array<int,6>&p,int l){int j=0;for(int i=0;i<l;i++)j=j*8+p[i];return j;}
void init(){
    for(int w=0;w<64;w++)for(int i=0;i<6;i++)weights[w]+=(w>>i)&1;
    for(int l=1;l<=6;l++){
        std::array<int,6> p={0,1,2,3,4,5};
        do{
            Perm m{};m.p=p;
            for(int w=0;w<(1<<l);w++)for(int j=0;j<l;j++)if((w>>j)&1)m.old[w]|=1<<p[j];
            pp[l].emplace(code(p,l),m);
        }while(std::next_permutation(p.begin(),p.begin()+l));
    }
}
void append(const Table&row,int l,Set& found){
    std::array<Word,6> sig{};std::array<int,6> p={0,1,2,3,4,5};
    for(int w=1;w<(1<<l);w++)if(row[w])for(int j=0;j<l;j++)if((w>>j)&1)
        sig[j]+=Word(static_cast<unsigned char>(row[w]))<<(5*(weights[w]-1));
    for(int j=0;j<l-1;j++)if(sig[j]>sig[l-1])return;
    std::sort(p.begin(),p.begin()+l,[&](int a,int b){return sig[a]!=sig[b]?sig[a]<sig[b]:a<b;});
    Table best(row.size(),char(100)),candidate(row.size(),0);
    int aut=0;
    auto permute=[&](auto&&self,int at)->void{
        if(at==l){
            const auto& image=pp[l].at(code(p,l)).old;
            for(int i=0;i<(1<<l);i++)candidate[i]=row[image[i]];
            if(candidate<best){best=candidate;aut=1;}else if(candidate==best)aut++;
            return;
        }
        int end=at+1;while(end<l&&sig[p[end]]==sig[p[at]])end++;
        do{self(self,end);}while(std::next_permutation(p.begin()+at,p.begin()+end));
    };permute(permute,0);
    if(!aut||fact[l]%aut)throw std::logic_error("orbit stabilizer");
    auto item=found.emplace(std::move(best),aut);if(item.first->second!=aut)throw std::logic_error("stabilizer changed");
    if(found.size()>1500000)throw std::runtime_error("bounded canonical-table memory");
}
Word pack(const Point&v,int l){Word w=0;for(int j=0;j<=l;j++)w|=Word(v[j])<<(5*j);return w;}
void extend(const Table&row,int l,Set&found){
    std::vector<int> groups[2];std::array<Word,2> sizes={1,1};
    std::vector<int> active;
    for(int j=0;j<(1<<l);j++)if(row[j])active.push_back(j);
    std::sort(active.begin(),active.end(),[&](int a,int b){return row[a]>row[b];});
    for(int w:active){int h=sizes[0]<=sizes[1]?0:1;groups[h].push_back(w);sizes[h]*=int(row[w])+1;}
    std::array<std::unordered_map<Word,std::vector<unsigned>>,2> bins;
    Point goal{};goal[0]=12;for(int j=1;j<=l;j++)goal[j]=6;
    for(int half=0;half<2;half++){
        auto rec=[&](auto&&self,int i,Point v,unsigned enc,unsigned scale)->void{
            if(i==int(groups[half].size())){bins[half][pack(v,l)].push_back(enc);return;}
            int w=groups[half][i];int max=std::min(int(row[w]),goal[0]-v[0]);
            for(int j=1;j<=l;j++)if((w>>(j-1))&1)max=std::min(max,goal[j]-v[j]);
            for(int z=0;z<=max;z++){
                self(self,i+1,v,enc+scale*z,scale*(1+int(row[w])));
                v[0]++;for(int j=1;j<=l;j++)if((w>>(j-1))&1)v[j]++;
            }
        };rec(rec,0,Point{},0,1);
    }
    Table next(row.size()*2,0);
    auto put=[&](unsigned encoded,int half){
        for(int w:groups[half]){
            int count=int(row[w]),part=encoded%(count+1);encoded/=count+1;
            next[w]=char(count-part);next[w+(1<<l)]=char(part);
        }
    };
    Word summed=pack(goal,l);
    for(const auto& a:bins[0]){
        auto b=bins[1].find(summed-a.first);if(b==bins[1].end())continue;
        for(auto left:a.second){put(left,0);for(auto right:b->second){put(right,1);append(next,l+1,found);}}
    }
}
int main(int argc,char**argv){
    init();Set layer;layer[Table(1,27)]=1;
    int max=argc>1?std::stoi(argv[1]):6;
    if(max>6||max<1)return 2;
    for(int l=0;l<max;l++){
        Set next;int num=0;
        for(auto& item:layer){extend(item.first,l,next);num++;
            if(l==5&&num%250==0)std::cout<<"parents "<<num<<"/"<<layer.size()<<" classes "<<next.size()<<std::endl;}
        Word raw=0;for(auto&x:next)raw+=fact[l+1]/x.second;
        std::cout<<"columns "<<l+1<<" classes "<<next.size()<<" labelings "<<raw<<std::endl;
        layer.swap(next);
    }
    if(max<6)return 0;
    std::array<Word,28> counts{},labelings{};
    std::vector<Table> tables;for(auto& x:layer)tables.push_back(x.first);std::sort(tables.begin(),tables.end());
    std::array<std::ofstream,28> streams;
    if(argc>2)for(int e=15;e<=27;e+=3)streams[e].open(std::string(argv[2])+"-"+std::to_string(e)+".txt");
    for(const auto& row:tables){
        int ex=0;for(int w=0;w<64;w++)if(weights[w]!=1&&weights[w]!=4)ex+=int(row[w]);
        counts[ex]++;labelings[ex]+=720/layer.at(row);
        if(streams[ex].is_open()){bool first=true;for(int w=0;w<64;w++)for(int j=0;j<int(row[w]);j++){
            if(!first)streams[ex]<<' ';first=false;streams[ex]<<w;}streams[ex]<<'\n';}
    }
    for(int e=0;e<=27;e++)if(counts[e])
        std::cout<<"exceptions "<<e<<" classes "<<counts[e]<<" labelings "<<labelings[e]<<'\n';
    return 0;
}
