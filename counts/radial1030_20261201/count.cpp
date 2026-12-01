// Count balanced choices of eight labelled triangle-plus-square two-factors.
// Each edge count has three private bits; adding at most four masks is carry-free.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Pairs = std::map<int, std::vector<Word>>;

Pairs pair_sums(const std::vector<Word>& first, const std::vector<Word>& second) {
    Pairs groups;
    for (Word a : first) for (Word b : second) groups[(a+b)&511].push_back(a+b);
    return groups;
}

std::vector<Word> sums(const Pairs& a, const Pairs& b, int low) {
    std::vector<Word> result;
    for (const auto& [key, left] : a) {
        auto right = b.find(low-key);
        if (right == b.end()) continue;
        for (Word x : left) for (Word y : right->second) result.push_back(x+y);
    }
    std::sort(result.begin(),result.end());
    return result;
}

int main() {
    std::array<std::vector<Word>,8> banks;
    for (auto& bank : banks) for (int i=0;i<105;++i) {
        unsigned mask;
        if (!(std::cin>>mask) || mask >= (1u<<21)) throw std::runtime_error("invalid two-factor");
        Word code=0;
        for (int j=0;j<21;++j) if ((mask>>j)&1) code |= Word(1)<<(3*j);
        bank.push_back(code);
    }
    std::array<Pairs,4> groups;
    for (int i=0;i<4;++i) groups[i]=pair_sums(banks[2*i],banks[2*i+1]);
    Word total=0, first_match=0, left_count=0, right_count=0;
    for (int i=0;i<=4;++i) for (int j=0;j<=4;++j) for (int k=0;k<=4;++k) {
        int key=64*i+8*j+k;
        auto a=sums(groups[0],groups[1],key);
        auto b=sums(groups[2],groups[3],key);
        left_count+=a.size(); right_count+=b.size();
        auto x=a.begin(), y=b.begin();
        while(x!=a.end() && y!=b.end()) {
            if (*x<*y) {++x;continue;}
            if (*y<*x) {++y;continue;}
            if (!first_match) first_match=*x;
            auto nx=std::upper_bound(x,a.end(),*x);
            auto ny=std::upper_bound(y,b.end(),*y);
            total+=Word(nx-x)*Word(ny-y);
            x=nx;y=ny;
        }
    }
    if (left_count!=121550625 || right_count!=left_count) throw std::runtime_error("incomplete join");
    std::cout<<total<<" "<<first_match<<"\n";
}
