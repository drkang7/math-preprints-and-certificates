// Independent row construction by a split into two disjoint coordinate intervals.
// This method is called only with six distinguished triangle orbits.
Domains half_domains() const {
    if(!core || n!=27 || need_t!=0) throw std::logic_error("binary-core domains required");
    using Buckets=std::vector<std::unordered_map<Key,std::vector<Mask>>>;
    const int split=n/2;
    auto half=[&](int begin,int length){
        Buckets out(length+1);
        auto visit=[&](auto&& self,int index,int count,Key total,Mask mask)->void{
            if(index==begin+length){
                out[count][total].push_back(mask);
                return;
            }
            self(self,index+1,count,total,mask);
            self(self,index+1,count+1,total+key[index],mask|(Mask(1)<<index));
        };
        visit(visit,begin,0,0,0);
        return out;
    };
    auto left=half(0,split),right=half(split,n-split);
    struct Request {int i;Mask blocked;Mask dbl;};
    std::vector<std::unordered_map<Key,std::vector<Request>>> requests(11);
    for(int i=0;i<n;i++) if(allowed_u[i] && sizes[i]>=minimum_weight){
        int count=10-sizes[i];
        for(int j=0;j<n;j++)if(j!=i)for(int k=0;k<j;k++)if(k!=i){
            Key subs=2*(key[j]+key[k]),wanted=utarget[i];
            if(subs>wanted)continue;
            Key target=wanted-subs;
            bool possible=true;
            for(int t=0;t<6;t++) if(((target>>(5*t))&31)>Key(count)){possible=false;break;}
            if(!possible)continue;
            Mask dbl=(Mask(1)<<j)|(Mask(1)<<k);
            requests[count][target].push_back({i,dbl|(Mask(1)<<i),dbl});
        }
    }
    Domains domains(n);
    for(int count=0;count<=10;count++)for(const auto& q:requests[count]){
        Key target=q.first;
        std::vector<Mask> candidates;
        for(int a=0;a<=count;a++){
            int b=count-a;
            if(a>split||b>n-split)continue;
            const auto* first=&left[a];const auto* last=&right[b];
            if(first->size()>last->size())std::swap(first,last);
            for(const auto& v:*first){
                if(v.first>target)continue;
                const auto other=last->find(target-v.first);
                if(other==last->end())continue;
                for(auto s:v.second)for(auto t:other->second)candidates.push_back(s|t);
            }
        }
        for(const auto& request:q.second)
            for(auto mask:candidates)if(!(mask&request.blocked))
                domains[request.i].push_back({mask,request.dbl});
    }
    return domains;
}
