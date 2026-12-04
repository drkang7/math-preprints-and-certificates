// A second generator for the selected rows. Enumerate all subsets of a fixed
// cardinality, then use each exact support sum to locate requesting pivots.
Domains counted_domains() const {
    struct Request { int pivot; Mask block; Mask doubles; };
    std::array<std::unordered_map<Key,std::vector<Request>>,11> wanted;
    for(int i=0;i<n;i++)if(sizes[i]>=minimum_weight && allowed_u[i]){
        const int remaining=10-sizes[i];
        for(int j=0;j<n;j++)if(j!=i)for(int k=0;k<j;k++)if(k!=i){
            Key target=0; bool feasible=true;
            for(int a=0;a<6;a++){
                const int v=6-3*((words[i]>>a)&1)-2*((words[j]>>a)&1)-2*((words[k]>>a)&1);
                if(v<0 || v>remaining){feasible=false;break;}
                target+=Key(v)<<(5*a);
            }
            if(!feasible)continue;
            Mask z=(Mask(1)<<j)|(Mask(1)<<k);
            wanted[remaining][target].push_back({i,z|(Mask(1)<<i),z});
        }
    }
    Domains domains(n);
    for(int width=0;width<=10;width++)if(!wanted[width].empty()){
        const auto &table=wanted[width];
        auto visit=[&](auto&&self,int first,int need,Mask subset,Key sum)->void{
            if(need==0){
                auto it=table.find(sum);
                if(it!=table.end())for(auto a:it->second)if(!(subset&a.block))
                    domains[a.pivot].push_back({subset,a.doubles});
                return;
            }
            for(int k=first;k<=n-need;k++)
                self(self,k+1,need-1,subset|(Mask(1)<<k),sum+key[k]);
        };
        visit(visit,0,width,0,0);
    }
    return domains;
}

