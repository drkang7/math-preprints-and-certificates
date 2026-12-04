#pragma once
#include <cstdint>
#include <vector>
#include <stdexcept>

class PrimeTable {
    std::vector<std::uint64_t> composite;
public:
    std::vector<int> primes;
    explicit PrimeTable(int high,bool collect=true):composite((static_cast<std::size_t>(high)/2+64)/64){
        for(int p=3;static_cast<std::int64_t>(p)*p<=high;p+=2){
            if(!is_prime(p))continue;
            for(std::int64_t d=static_cast<std::int64_t>(p)*p;d<=high;d+=2*p){
                auto i=static_cast<std::size_t>(d)/2;composite[i/64]|=std::uint64_t(1)<<(i%64);
            }
        }
        if(collect){
            if(high>=2)primes.push_back(2);
            for(int d=3;d<=high;d+=2)if(is_prime(d))primes.push_back(d);
        }
    }
    bool is_prime(int v)const{
        if(v==2)return true;
        if(v<2||v%2==0)return false;
        auto i=static_cast<unsigned>(v)/2;
        return !(composite[i/64]>>(i%64)&1);
    }
};
