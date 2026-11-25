// Independent enumeration by first occurrence of symbols and by unordered colour subsets.
#include <algorithm>
#include <array>
#include <bit>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using Sheet=std::array<int,7>;
using Starter=std::array<int,21>;
std::array<int,21> symbols{};
int edge[7][7], meet[21][21], domain[3][7];
std::set<Sheet> first;
void check(bool ok){if(!ok)throw std::runtime_error("enumerations disagree");}
Sheet signature(const Sheet& s){
    Sheet best{};best.fill(128);
    for(int start=0;start<7;start++)for(int step:{1,6}){
        Sheet masks{};
        for(int k=0;k<7;k++){
            int e=s[(start+step*k)%7];
            for(int a=0;a<7;a++)if((symbols[e]>>a)&1)masks[a]|=1<<k;
        }
        std::sort(masks.begin(),masks.end());best=std::min(best,masks);
    }
    return best;
}
bool balanced(const Sheet& a,const Sheet& b,int u,int v){
    for(int d=(u==v);d<(u==v?4:7);d++){
        int x=0; for(int j=0;j<7;j++)x+=meet[a[j]][b[(j+d)%7]];
        if(x+meet[domain[u][0]][domain[v][d]]!=4)return false;
    }
    return true;
}
void initial(Sheet& s,int position,int nextSymbol,unsigned used){
    if(position==7){if(balanced(s,s,0,0))first.insert(signature(s));return;}
    for(int i=0;i<7 && i<=nextSymbol;i++)for(int j=i+1;j<7 && j<=std::max(i+1,nextSymbol);j++){
        int e=edge[i][j];if((used>>e)&1)continue;
        s[position]=e;
        initial(s,position+1,std::max(nextSymbol,j+1),used|(1u<<e));
    }
}
int internal(const Sheet& s){
    int n=0;for(int i=0;i<7;i++)for(int j=0;j<i;j++)n+=meet[s[i]][s[j]];return n;
}
std::vector<Sheet> orders(const Sheet& a,Sheet s,int u){
    std::vector<Sheet> v;
    do{if(balanced(s,s,u,u) && balanced(a,s,0,u))v.push_back(s);}while(std::next_permutation(s.begin(),s.end()));
    return v;
}
void extend(const Sheet& a,std::set<Starter>& hits){
    std::vector<int> unused;
    for(int j=0;j<21;j++)if(std::find(a.begin(),a.end(),j)==a.end())unused.push_back(j);
    for(unsigned mask=0;mask<(1u<<14);mask++)if(std::popcount(mask)==7){
        Sheet b,c;int nb=0,nc=0;
        for(int j=0;j<14;j++)if((mask>>j)&1)b[nb++]=unused[j];else c[nc++]=unused[j];
        if(internal(b)!=11 || internal(c)!=11)continue;
        auto bs=orders(a,b,1);if(bs.empty())continue;
        auto cs=orders(a,c,2);
        for(const auto& y:bs)for(const auto& z:cs)if(balanced(y,z,1,2)){
            Starter st{};
            for(int j=0;j<7;j++){st[domain[0][j]]=a[j];st[domain[1][j]]=y[j];st[domain[2][j]]=z[j];}
            hits.insert(st);
        }
    }
}
int main(int argc,char** argv){
    check(argc==3);
    int k=0;for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
        edge[a][b]=edge[b][a]=k;symbols[k++]=(1<<a)|(1<<b);
    }
    for(int a=0;a<21;a++)for(int b=0;b<21;b++)meet[a][b]=(symbols[a]&symbols[b])!=0;
    for(int i=0;i<3;i++)for(int j=0;j<7;j++)domain[i][j]=edge[j][(j+(1<<i))%7];
    Sheet current;initial(current,0,0,0);
    std::ifstream file(argv[1]),completions(argv[2]);std::string tag;
    std::set<Sheet> recorded;std::set<Starter> hits,expected;
    while(file>>tag){
        check(tag=="SHEET");for(auto& x:current)file>>x;
        check(recorded.insert(signature(current)).second);extend(current,hits);
    }
    while(completions>>tag){
        check(tag=="HIT");Starter s;for(auto& x:s)completions>>x;check(expected.insert(s).second);
    }
    check(recorded==first && first.size()==236 && hits==expected && expected.size()==17);
    std::cout<<first.size()<<" cyclic first sheets; "<<hits.size()<<" complete starters; independent sets agree exactly\n";
}
