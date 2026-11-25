// Independent graph6 decoder, all-pairs test, intrinsic label-colour and pivot audit.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int n = 1029, words = 17;
using Word = uint64_t;
using Row = std::array<Word,words>;
using Graph = std::array<Row,n+1>;
using Signature = std::vector<int>;
void check(bool ok) { if (!ok) throw std::runtime_error("invalid certificate"); }
bool edge(const Row& row,int v) { return (row[v/64] >> (v%64)) & 1; }
void setbit(Row& row,int v) { row[v/64] |= Word(1)<<(v%64); }
Graph decode(const std::string& line) {
    check(line.size()==4+(n*(n-1)/2+5)/6 && line[0]=='~');
    check(((line[1]-63)*64+line[2]-63)*64+line[3]-63==n);
    Graph g{}; int t=0;
    for(int v=0;v<n;v++) for(int u=0;u<v;u++,t++) {
        if(((line[4+t/6]-63)>>(5-t%6))&1) { setbit(g[v],u); setbit(g[u],v); }
    }
    return g;
}
int common(const Row& a,const Row& b) {
    int r=0; for(int w=0;w<words;w++) r+=std::popcount(a[w]&b[w]); return r;
}
int four(const Graph& g,int v) {
    int total=0;
    Row later=g[v];
    for(int a=0;a<=n;a++) if(edge(later,a)) {
        later[a/64]^=Word(1)<<(a%64);
        Row usable{};
        for(int i=a/64;i<words;i++) usable[i]=later[i]&g[a][i];
        for(int w=a/64;w<words;w++) while(usable[w]){
            int b=64*w+std::countr_zero(usable[w]); usable[w]&=usable[w]-1;
            for(int t=w;t<words;t++)total+=std::popcount(usable[t]&g[b][t]);
        }
    }
    return total;
}
Graph isolate(const Graph& g,int q) {
    Graph s=g;
    for(int v=0;v<=n;v++) {
        bool other=edge(g[q],v);
        for(int w=0;w<words;w++) {
            Word toggle=g[q][w]; if(other)toggle=~toggle;
            s[v][w]^=toggle;
        }
        s[v].back()&=(Word(1)<<((n+1)%64))-1;
    }
    check(common(s[q],s[q])==0);
    return s;
}
void check_record(const Graph& pivoted,int omitted) {
    std::string raw;
    check(bool(std::getline(std::cin,raw)));
    Graph g=decode(raw);
    for(int i=0;i<n;i++){
        check(common(g[i],g[i])==500);
        for(int j=0;j<i;j++) {
            bool adj=edge(g[i],j);
            check(adj==edge(pivoted[i+(i>=omitted)],j+(j>=omitted)));
            check(common(g[i],g[j])==(adj?235:250));
        }
    }
}
struct Witness { int pivot,vertex,value; };
int main(int argc,char** argv) {
    check(argc==3 || (argc==4 && std::string(argv[3])=="--deck"));
    bool deck=argc==4;
    std::ifstream input(argv[1]),file(argv[2]);
    std::vector<std::vector<Witness>> certificates(135);
    int i,q,v,k;
    while(file>>i>>q>>v>>k) {
        check(i>0 && i<=134 && q>=0 && q<n && q%49==0 && v>=0 && v<=n && q!=v);
        certificates[i].push_back({q,v,k});
    }
    std::set<int> native;
    std::set<Signature> histograms;
    std::set<int> witnessed;
    int klass=0, all=0, added=0;
    std::string line;
    while(std::getline(input,line)) {
        klass++; Graph g=decode(line);
        for(int a=0;a<n;a++){
            check(common(g[a],g[a])==500);
            for(int b=0;b<a;b++)check(common(g[a],g[b])==(edge(g[a],b)?235:250));
        }
        Signature counts;
        for(int label=0;label<21;label++)counts.push_back(four(g,49*label));
        native.insert(counts.begin(),counts.end());
        auto sorted=counts; std::sort(sorted.begin(),sorted.end());
        bool fresh=histograms.insert(sorted).second;
        if(klass>80)check(fresh);
        // The affine translations act transitively in each 49-vertex label.
        // Refine the four-clique colours by the multiset of neighbour colours.
        // In this equitable partition every other label contributes 25 neighbours
        // regardless of slope, so instead use the induced subgraph on two colours.
        // The matrix below records rooted four-cliques with the second vertex
        // in a specified intrinsic colour class; invariant even if labels coincide.
        if(klass>80) {
            std::set<Signature> refined, chosen;
            std::set<int> listed;
            for(const auto& w:certificates[klass])listed.insert(w.pivot);
            std::map<int,int> colours;
            for(int h:sorted)if(!colours.contains(h)){int next=colours.size();colours[h]=next;}
            for(int label=0;label<21;label++){
                int x=49*label;
                Signature key(colours.size()+1); key[0]=counts[label];
                for(int y=0;y<n;y++)if(edge(g[x],y)){
                    Row shared{};
                    for(int w=0;w<words;w++) shared[w]=g[x][w]&g[y][w];
                    int oriented=0;
                    for(int w=0;w<words;w++) for(Word s=shared[w];s;s&=s-1)
                        oriented+=common(shared,g[64*w+std::countr_zero(s)]);
                    key[1+colours[counts[y/49]]]+=oriented/2;
                }
                refined.insert(key);
                if(listed.contains(x))chosen.insert(key);
            }
            check(chosen==refined && refined.size()==certificates[klass].size());
            added+=1+refined.size();
        }
        if(deck && klass>80)check_record(g,n);
        std::set<int> pivots;
        for(auto [pivot,vertex,expected]:certificates[klass]){
            check(pivots.insert(pivot).second);
            Graph switched=isolate(g,pivot);
            int observed=four(switched,vertex);check(expected==observed);
            if(deck && klass>80)check_record(switched,pivot);
            witnessed.insert(observed);all++;
        }
    }
    if(deck){check(!std::getline(std::cin,line));std::cout<<added<<" exported descendants: all "<<(int64_t(added)*n*(n-1)/2)<<" pairs and all pivot identities verified\n";}
    for(int h:witnessed)check(!native.contains(h));
    check(klass==134 && all==2040 && added==1134 && native.size()==420);
    std::cout<<"134 bases, all degrees and all 70873404 unordered pairs verified\n"
             <<native.size()<<" native four-clique values; 54 fresh base histograms\n"
             <<all<<" switched witnesses outside the common native set\n"
             <<added<<" additional descendants distinguished by rooted clique colours\n";
}
