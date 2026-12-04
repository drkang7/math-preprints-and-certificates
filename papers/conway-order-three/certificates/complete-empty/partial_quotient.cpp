#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef QUOTIENT_HALF_ROWS
#include <unordered_map>
#endif
#ifdef _MSC_VER
#include <intrin.h>
#endif

using Mask = std::uint32_t;
using Key = std::uint64_t;
struct Row { Mask one, two; };
struct Subset { Key key; Mask mask; };
using Domains = std::vector<std::vector<Row>>;
using Small = std::int64_t;
#if defined(__SIZEOF_INT128__)
using Wide = __int128;
Wide cross(Small a,Small b) {return Wide(a)*b;}
#else
using Wide = Small;
Wide cross(Small a,Small b) {
    if (a && b && std::abs(a)>std::numeric_limits<Small>::max()/std::abs(b)/2)
        throw std::overflow_error("exact minor exceeds compiler integer width");
    return a*b;
}
#endif
struct Gram {
    Small denominator=1;
    std::array<std::array<Small,27>,27> entries;
};

int population(Mask m) {
#ifdef _MSC_VER
    return int(__popcnt(m));
#else
    return __builtin_popcount(m);
#endif
}

int value(Row r, int j) {
    return int((r.one >> j) & 1) + 2 * int((r.two >> j) & 1);
}
int dot(Row a, Row b) {
    return population(a.one & b.one) + 2 * (population(a.one & b.two)
            + population(a.two & b.one)) + 4 * population(a.two & b.two);
}

struct Solver {
    int t, n, case_id;
    std::vector<int> words;
    std::vector<int> sizes;
    std::vector<Key> key, target, utarget;
    std::vector<bool> allowed_t, allowed_u;
    std::vector<std::vector<int>> overlap;
    std::vector<Row> answer;
    Gram initial_gram;
    std::uint64_t nodes = 0;
    bool inspect=false, timed_out=false, meeting=false, core=false, use_gram=false, triple_roots=false;
    std::array<Mask,6> fixed_neighbors{};
    std::array<int,6> fixed_core{};
    int minimum_weight=0, nactive=0;
    int gram_scale=6, root_total=0,root_tried=0;
    std::string types, monodromy="012";
    int need_t=6;
    double limit=0;
    std::chrono::steady_clock::time_point began;

    void prepare() {
        int cells=core?6:(meeting?8:3*t);
        if (n!=33-cells || (!core && (t<2 || t>4))) throw std::runtime_error("dimensions");
        if (types.empty()) types=std::string(t,'U');
        if (int(types.size())!=t) throw std::runtime_error("grid types");
        std::vector<std::vector<int>> sel(cells,std::vector<int>(cells));
        if(core) {
            int a=0; for(int i=0;i<6;++i){sel[i][i]=2;for(int j=i+1;j<6;++j) {
                int code=case_id>=400000000?(case_id-400000000)/10000:case_id/10;
                sel[i][j]=sel[j][i]=(code>>a)&1;
                if(sel[i][j]){fixed_core[i]|=1<<j;fixed_core[j]|=1<<i;} ++a;}}
            for(int k=0;k<n;++k) for(int i=0;i<6;++i) if(words[k]>>i&1) fixed_neighbors[i]|=Mask(1)<<k;
        } else if(meeting) {
            for(int i=0;i<5;++i) sel[i][i]=2;
            for (auto [a,b]:std::vector<std::pair<int,int>>{{0,1},{0,2},{0,3},{0,4},{1,2},{3,4},{0,5},{1,6},{3,6},{2,7},{4,7}})
                sel[a][b]=sel[b][a]=1;
            for(int i=5;i<8;++i) for(int j=5;j<i;++j) sel[i][j]=sel[j][i]=2;
        } else for (int a=0;a<t;++a) for(int b=0;b<=a;++b) for(int x=0;x<3;++x) for(int y=0;y<3;++y) {
            int z=0;
            if (a==b) z=types[a]=='U' ? 2*(x!=y) : 1+(x==y);
            else if (t==3 && a==2 && b==0) z=monodromy[x]-'0'==y;
            else z=x==y;
            sel[3*a+x][3*b+y]=sel[3*b+y][3*a+x]=z;
        }
        need_t=6;
        for(int a=0;a<cells;++a) if(sel[a][a]==2) --need_t;
        if(need_t<0) throw std::runtime_error("too many occupied T orbits");
        std::vector<std::vector<int>> inc(n,std::vector<int>(cells)); sizes.resize(n);
        key.assign(n,0);
        target.assign(n,0);
        utarget.assign(n,0); allowed_t.assign(n,true); allowed_u.assign(n,true);
        for (int i=0; i<n; ++i) {
            int word=words[i];
            if (core) {
                for(int j=0;j<6;++j) inc[i][j]=(word>>j)&1;
                word>>=6;
            } else if (meeting) {
                int c=word/5, m=word%5;
                if(c<0 || c>2) throw std::runtime_error("crossing-grid alphabet");
                inc[i][5+c]=1;
                if(m==0) inc[i][0]=1;
                else {inc[i][1+(m-1)/2]=1; inc[i][3+(m-1)%2]=1;}
                word=0;
            } else for (int a=t-1; a>=0; --a) {
                int c=word%3; word/=3;
                inc[i][3*a+c]=1;
            }
            if (word) throw std::runtime_error("alphabet");
            sizes[i]=std::accumulate(inc[i].begin(),inc[i].end(),0);
            for (int a=0;a<cells;++a) {
                key[i]+=Key(inc[i][a])<<(5*a);
                int u=6-inc[i][a];
                for (int b=0;b<cells;++b) u-=inc[i][b]*sel[b][a];
                int tr=u-2*inc[i][a];
                if(u<0) allowed_u[i]=false; else utarget[i]+=Key(u)<<(5*a);
                if(tr<0) allowed_t[i]=false; else target[i]+=Key(tr)<<(5*a);
            }
        }
        for(int u=0;u<cells;++u) for(int v=0;v<=u;++v) {
            int count=0,expected=12*(u==v)+6-sel[u][v];
            for(int z=0;z<cells;++z) expected-=sel[u][z]*sel[z][v];
            for(const auto& row:inc) count+=row[u]*row[v];
            if(count!=expected) throw std::runtime_error("selected Gram");
        }
        overlap.assign(n,std::vector<int>(n));
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
            overlap[i][j]=std::inner_product(inc[i].begin(),inc[i].end(),inc[j].begin(),0);
        answer.resize(n);
    }

    std::vector<Subset> subsets(int k) const {
        std::vector<Subset> result;
        std::size_t number=1;
        for (int i=0; i<k; ++i) number=number*(n-i)/(i+1);
        result.reserve(number);
        auto visit = [&](auto&& self, int at, int need, Key sum, Mask mask) -> void {
            if (need==0) { result.push_back({sum,mask}); return; }
            for (int j=at; j<=n-need; ++j) self(self,j+1,need-1,sum+key[j],mask|(Mask(1)<<j));
        };
        visit(visit,0,k,0,0);
        if (number!=result.size()) throw std::runtime_error("subset count");
        std::sort(result.begin(),result.end(),[](Subset a,Subset b){return a.key<b.key;});
        return result;
    }

    Domains build() const {
        Domains d(n);
        for (int triangles : {1,0}) {
            if (triangles && need_t==0) continue;
            for (int width=*std::min_element(sizes.begin(),sizes.end());width<=*std::max_element(sizes.begin(),sizes.end());++width){
            auto table=subsets((triangles ? 12 : 10)-width);
            for (int i=0; i<n; ++i) {
                if(sizes[i]!=width) continue;
                if (triangles ? !allowed_t[i] : !allowed_u[i]) continue;
                const Mask diag=Mask(1)<<i;
                auto append = [&](Key sought, Mask dbl, Mask block) {
                    auto p=std::lower_bound(table.begin(),table.end(),sought,
                        [](Subset s,Key k){return s.key<k;});
                    for (;p!=table.end() && p->key==sought;++p)
                        if ((p->mask & block)==0) d[i].push_back({p->mask,dbl});
                };
                if (triangles) append(target[i],diag,diag);
                else for (int j=0; j<n; ++j) if (j!=i) for (int k=0; k<j; ++k) if (k!=i) {
                    Key extra=2*(key[j]+key[k]), wanted=utarget[i];
                    Mask dbl=(Mask(1)<<j)|(Mask(1)<<k);
                    if (extra<=wanted) append(wanted-extra,dbl,dbl|diag);
                }
            }
            }
        }
        return d;
    }

    bool refine_gram(const Gram& before,Gram& next,int pivot,Row row,const std::vector<int>& rem,
                     std::array<std::array<Mask,3>,27>& permit) const {
        const Small det=before.entries[pivot][pivot], old=before.denominator;
        if(det<0) return false;
        std::array<Small,27> z{};
        for(int j:rem) {
            z[j]=before.entries[pivot][j]-gram_scale*old*value(row,j);
            if(det==0 && z[j]!=0) return false;
        }
        next.denominator=det?det:old;
        for(int j:rem) for(int k:rem) if(k<=j) {
            Small v=before.entries[j][k];
            if(det) {
                Wide top=cross(det,v)-cross(z[j],z[k]);
                if(top%old) throw std::runtime_error("fraction-free division");
                Wide q=top/old;
                if(q< -Wide(std::numeric_limits<Small>::max())/200 || q>Wide(std::numeric_limits<Small>::max())/200)
                    throw std::overflow_error("stored minor");
                v=Small(q);
            }
            next.entries[j][k]=next.entries[k][j]=v;
            if(j==k && v<0) return false;
        }
        for(int j:rem) for(int k:rem) if(k<j) {
            bool good=false;
            for(int a=0;a<=2;++a) {
                Small u=next.entries[j][k]-gram_scale*next.denominator*a;
                if(cross(u,u)<=cross(next.entries[j][j],next.entries[k][k])) {
                    permit[j][a]|=Mask(1)<<k; permit[k][a]|=Mask(1)<<j; good=true;
                }
            }
            if(!good) return false;
        }
        return true;
    }

    void initial_prune(Domains& d) const {
        const auto& g=initial_gram.entries;
        std::array<std::array<int,27>,27> allowed{};
        auto corr=[&](int i,int j,int edge){return g[i][j]-gram_scale*edge;};
        for(int i=0;i<n;++i) for(int j=0;j<i;++j) for(int a=0;a<3;++a) {
            Small r=corr(i,j,a);
            if(r*r<=g[i][i]*g[j][j]) allowed[i][j]=allowed[j][i]=allowed[i][j]|(1<<a);
        }
        bool changed=true;
        while(changed) {
            changed=false;
            for(int i=0;i<n;++i) for(int j=0;j<i;++j) for(int a=0;a<3;++a) {
                if(!(allowed[i][j]&(1<<a))) continue;
                Small x=corr(i,j,a);
                for(int k=0;k<n;++k) if(k!=i && k!=j) {
                    bool ok=false;
                    for(int b=0;b<3&&!ok;++b) if(allowed[i][k]&(1<<b)) {
                        Small y=corr(i,k,b);
                        for(int c=0;c<3;++c) if(allowed[j][k]&(1<<c)) {
                            Small z=corr(j,k,c);
                            Small det=g[i][i]*g[j][j]*g[k][k]+2*x*y*z-g[i][i]*z*z-g[j][j]*y*y-g[k][k]*x*x;
                            if(det>=0){ok=true;break;}
                        }
                    }
                    if(!ok){allowed[i][j]=allowed[j][i]=allowed[i][j]&~(1<<a);changed=true;break;}
                }
            }
        }
        for(int i=0;i<n;++i){
            std::array<Mask,3> forbid{}; Mask candidates_minus{};
            bool integral_root=g[i][i]==2*gram_scale;
            for(int j=0;j<n;++j) if(j!=i) {
                integral_root=integral_root && g[i][j]%gram_scale==0;
                if(g[i][j]==0) candidates_minus|=Mask(1)<<j;
                for(int a=0;a<3;++a) if(!(allowed[i][j]&(1<<a))) forbid[a]|=Mask(1)<<j;
            }
            d[i].erase(std::remove_if(d[i].begin(),d[i].end(),[&](Row r){
                if((r.one&forbid[1]) || (r.two&forbid[2]) || (~(r.one|r.two)&forbid[0])) return true;
                if(integral_root) {
                    // The root already has scalar product +2 at index i, hence it cannot have two -2 entries.
                    if(population(r.two&candidates_minus)>=2) return true;
                    int others=0;
                    for(int j=0;j<n;++j) if(j!=i && std::abs(corr(i,j,value(r,j)))==2*gram_scale) {
                        if(corr(i,j,value(r,j))>0 || ++others>1) return true;
                    }
                }
                if(triple_roots) for(int a=0;a<6;++a) if((words[i]>>a)&1)
                    for(int b=0;b<a;++b) if(((words[i]&fixed_core[a])>>b)&1) {
                        const Mask outside=~(Mask(1)<<i), both=fixed_neighbors[a]&fixed_neighbors[b];
                        if(r.two & both & outside) return true;
                        Mask negative=((r.one&both)|(r.two&(fixed_neighbors[a]^fixed_neighbors[b])))&outside;
                        int known=population(Mask(fixed_core[a]&fixed_core[b]&words[i]));
                        if(known+population(negative)>1) return true;
                    }
                return false;
            }),d[i].end());
        }
    }

    std::vector<std::pair<int,int>> repeated(const std::vector<int>& free,const std::vector<int>& part,int p) const {
        std::array<int,27> last;last.fill(-1);
        std::vector<std::pair<int,int>> result;
        for(int j:free) if(j!=p) {int &i=last[part[j]];if(i>=0) result.push_back({i,j});i=j;}
        return result;
    }

    bool ordered(Row row,const std::vector<std::pair<int,int>>& repeat) const {
        for(auto [i,j]:repeat) if(value(row,i)>value(row,j)) return false;
        return true;
    }

    bool root_pair(int i,int j,Row x,Row y) const {
        int common=words[i]&words[j];
        if(!common) return true;
        Mask other=~((Mask(1)<<i)|(Mask(1)<<j));
        if(x.two&y.two&other) return false;
        Mask three=((x.two&y.one)|(x.one&y.two))&other;
        Mask two=((x.one&y.one)|(x.two&~(y.one|y.two))|(y.two&~(x.one|x.two)))&other;
        for(int a=0;a<6;++a) if(common>>a&1) {
            if(three&fixed_neighbors[a]) return false;
            if(population(Mask(common&fixed_core[a]))+population(three|(two&fixed_neighbors[a]))>1) return false;
        }
        return true;
    }

    bool search(const Domains& d, const std::vector<int>& free,
                const std::vector<int>& partition, int triangles,const Gram* gram) {
        ++nodes;
        if (limit>0 && std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count()>limit) {
            timed_out=true; return false;
        }
        if (free.empty()) return triangles==need_t;
        std::vector<int> all_free;
        for(int j=0;j<n;j++) if(partition[j]>=0)all_free.push_back(j);
        int lower=triangles, upper=triangles, p=free.front();
        for (int j:free) {
            if (d[j].empty()) return false;
            if (d[j].size()<d[p].size()) p=j;
            bool has_t=false, has_u=false;
            for (Row r:d[j]) { if (value(r,j)==2) has_t=true; else has_u=true; if (has_u && has_t) break; }
            upper+=has_t; lower+=!has_u;
        }
        if (lower>need_t || upper<need_t) return false;
        if(core && free.size()==std::size_t(nactive)) {
            std::array<bool,27> scanned{}; root_total=std::numeric_limits<int>::max();
            for(int j:free) if(!scanned[partition[j]]) {
                scanned[partition[j]]=true; auto rows=repeated(all_free,partition,j);
                int size=0;
                for(Row r:d[j]) if(ordered(r,rows) && ++size>=root_total) break;
                if(size<root_total) {root_total=size;p=j;}
            }
        }
        std::vector<int> rem;
        for (int j:free) if (j!=p) rem.push_back(j);
        const auto ties=repeated(all_free,partition,p);
        for (Row row:d[p]) {
            if (timed_out) return false;
            int type=value(row,p)==2;
            if (triangles+type>need_t) continue;
            // Relabel within equal words that have identical entries to every selected row.
            if(!ordered(row,ties)) continue;
            if(free.size()==std::size_t(nactive)) ++root_tried;
            std::vector<int> part(n,-1);
            std::array<std::array<int,3>,27> refinement;
            for(auto& q:refinement)q={-1,-1,-1};
            int next_class=0;
            std::vector<int> all_rem;
            for (int j:all_free) if(j!=p) {
                all_rem.push_back(j);
                int z=value(row,j), cl=partition[j];
                if (refinement[cl][z]<0) refinement[cl][z]=next_class++;
                part[j]=refinement[cl][z];
            }
            Gram next;
            std::array<std::array<Mask,3>,27> permit{};
            Mask rem_mask=0;
            if(gram) {
                if(!refine_gram(*gram,next,p,row,all_rem,permit)) continue;
                for(int j:all_rem) rem_mask|=Mask(1)<<j;
            }
            Domains updated(n);
            bool compatible=true;
            for (int j:rem) {
                int edge=value(row,j), required=6-overlap[p][j]-edge;
                for (Row other:d[j]) if (value(other,p)==edge && dot(row,other)==required) {
                    if(triple_roots && edge==2 && !root_pair(p,j,row,other)) continue;
                    if(gram) {
                        Mask off=rem_mask & ~(Mask(1)<<j);
                        if ((other.one & off & ~permit[j][1]) || (other.two & off & ~permit[j][2]) ||
                            (off & ~(other.one|other.two) & ~permit[j][0])) continue;
                    }
                    updated[j].push_back(other);
                }
                if (updated[j].empty()) {compatible=false;break;}
            }
            if (compatible) {
                answer[p]=row;
                if (search(updated,rem,part,triangles+type,gram?&next:nullptr)) return true;
            }
        }
        return false;
    }

#ifdef QUOTIENT_HALF_ROWS
#include "partial_rows.hpp"
#ifdef QUOTIENT_COUNTED_ROWS
#include "counted_rows.hpp"
#endif
#endif
    bool run() {
        prepare();
        if(use_gram) for(int i=0;i<n;++i) for(int j=0;j<i;++j) if(words[i]==words[j])
            for(int z=0;z<n;++z) if(initial_gram.entries[i][z]-3*gram_scale*(i==z)
                !=initial_gram.entries[j][z]-3*gram_scale*(j==z))
                throw std::runtime_error("equal word has distinct projection");
#ifdef QUOTIENT_HALF_ROWS
        #ifdef QUOTIENT_COUNTED_ROWS
        auto d=core?counted_domains():build();
#else
        auto d=core?half_domains():build();
#endif
#ifdef QUOTIENT_COMPARE_ROWS
        if(core) {
            auto reference=build();
            auto less=[](const Row& a,const Row& b){return a.one==b.one?a.two<b.two:a.one<b.one;};
            for(int j=0;j<n;j++){
                auto candidate=d[j],expected=std::move(reference[j]);
                std::sort(candidate.begin(),candidate.end(),less);
                std::sort(expected.begin(),expected.end(),less);
                if(candidate.size()!=expected.size())throw std::logic_error("row domain count disagrees");
                for(size_t i=0;i<candidate.size();i++)
                    if(candidate[i].one!=expected[i].one || candidate[i].two!=expected[i].two)
                        throw std::logic_error("specific domain row disagrees");
            }
        }
#endif
#else
        auto d=build();
#endif
        if(use_gram) initial_prune(d);
        if (inspect || limit>0) {
            std::cout<<"case "<<case_id<<" row-domain sizes";
            for (const auto& v:d) std::cout<<' '<<v.size();
            std::cout<<std::endl;
        }
        if (inspect) return false;
        began=std::chrono::steady_clock::now();
        std::vector<int> free,part(n),distinct=words;
        for(int j=0;j<n;j++)if(sizes[j]>=minimum_weight)free.push_back(j);
        nactive=int(free.size());
        std::sort(distinct.begin(),distinct.end());
        distinct.erase(std::unique(distinct.begin(),distinct.end()),distinct.end());
        for (int i=0;i<n;++i) part[i]=int(std::lower_bound(distinct.begin(),distinct.end(),words[i])-distinct.begin());
        bool hit=search(d,free,part,0,use_gram?&initial_gram:nullptr);
        if (hit && nactive==n) {
            for (int i=0;i<n;++i) for(int j=0;j<n;++j)
                if (value(answer[i],j)!=value(answer[j],i) || dot(answer[i],answer[j])+value(answer[i],j)
                        !=6+12*(i==j)-overlap[i][j]) throw std::runtime_error("complete matrix");
        }
        return hit;
    }
};

int main(int argc, char** argv) {
    const auto start=std::chrono::steady_clock::now();
    bool inspect=false, meeting=false,core=false,gram=false,triple=false; int cut=0,scale=6; double limit=0; std::string types, monodromy="012";
    for (int i=1;i<argc;++i) {
        if (std::string(argv[i])=="--min-weight" && i+1<argc) cut=std::stoi(argv[++i]);
        else if (std::string(argv[i])=="--inspect") inspect=true;
        else if(std::string(argv[i])=="--meeting") meeting=true;
        else if(std::string(argv[i])=="--core") core=true;
        else if(std::string(argv[i])=="--gram") gram=true;
        else if(std::string(argv[i])=="--triple-roots") triple=true;
        else if(std::string(argv[i])=="--scale" && i+1<argc) scale=std::stoi(argv[++i]);
        else if(std::string(argv[i])=="--seconds" && i+1<argc) limit=std::stod(argv[++i]);
        else if(std::string(argv[i])=="--types" && i+1<argc) types=argv[++i];
        else if(std::string(argv[i])=="--monodromy" && i+1<argc) monodromy=argv[++i];
        else throw std::runtime_error("arguments");
    }
    int t,n,c, tested=0,hits=0, unfinished=0; std::uint64_t nodes=0;
    while (std::cin>>t>>n>>c) {
        Solver s{t,n,c}; s.minimum_weight=cut; s.words.resize(n); s.inspect=inspect; s.limit=limit;
        s.types=types; s.monodromy=monodromy; s.meeting=meeting; s.core=core; s.use_gram=gram; s.gram_scale=scale;s.triple_roots=triple;
        for (auto& w:s.words) if (!(std::cin>>w)) throw std::runtime_error("incomplete input");
        if(gram) for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            if(!(std::cin>>s.initial_gram.entries[i][j])) throw std::runtime_error("Gram input");
        bool hit=s.run(); ++tested; hits+=hit; nodes+=s.nodes;
        unfinished+=s.timed_out||inspect;
        if(s.timed_out) std::cout<<"case "<<c<<" time limit, no conclusion, root "<<s.root_tried<<'/'<<s.root_total<<std::endl;
        if(hit && cut)std::cout<<"PARTIAL admissible "<<c<<std::endl;
        if (hit && !cut) {
            std::cout<<"CASE "<<c<<" COMPLETE"<<'\n';
            for (auto r:s.answer) {for (int j=0;j<n;++j) std::cout<<value(r,j); std::cout<<'\n';}
        }
        if (t==3 || core || tested%100==0) std::cout<<"tested "<<tested<<" last "<<c<<" nodes "<<s.nodes<<" total "<<nodes<<" hits "<<hits<<std::endl;
    }
    std::cout<<"FINAL tested "<<tested<<" hits "<<hits<<" nodes "<<nodes;
    if(unfinished) std::cout<<" unfinished "<<unfinished;
    std::cout<<" seconds "
             <<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
    return 0;
}
