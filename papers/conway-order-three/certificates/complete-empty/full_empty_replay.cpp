// Full, time-unlimited replay for a stream of certified stopping depths.
#define main original_command_line
#include "partial_quotient.cpp"
#undef main

int main(){
    int orbit,weight;
    while(std::cin>>orbit>>weight){
        if(orbit<0 || (weight!=0 && weight!=2 && weight!=3 && weight!=4))return 2;
        Solver s{6,27,400000000+(orbit%10000)};
        s.core=true;s.use_gram=true;s.triple_roots=true;s.gram_scale=9;
        s.minimum_weight=weight;s.words.resize(27);
        for(int &w:s.words)if(!(std::cin>>w) || w<0 || w>63)return 3;
#ifdef QUOTIENT_REVERSE_COORDINATES
        std::reverse(s.words.begin(),s.words.end());
#endif
        for(int i=0;i<27;i++)for(int j=0;j<27;j++){
            int a=s.words[i],b=s.words[j],x=population(a),y=population(b);
            s.initial_gram.entries[i][j]=3+27*(i==j) -6 +3*(x+y)
                    -9*population(a&b)+(2-x)*(2-y);
        }
        bool possible=s.run();
        if(s.timed_out || possible || !s.nodes){
            std::cerr<<"unclosed "<<orbit<<" cutoff "<<weight<<" nodes "<<s.nodes<<std::endl;
            return 1;
        }
        std::cout<<orbit<<" "<<weight<<" "<<s.nodes<<std::endl;
    }
    return 0;
}

