// Enumerate nine-subsets of AG(2,7) up to affine equivalence.
// Output the four-direction masks admitting a 5-regular partner.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Nine = std::array<int,9>;
constexpr Word five_per_row = 0x555555555ULL;

int choose[50][10]{};
int point_index[49]{};
unsigned char inverse_basis[49][49][49]{};
Word neighborhood[70][49]{};
Word packed_degrees[512]{};

int subtract_points(int a, int b) {
    return 7*((a/7-b/7+7)%7)+(a%7-b%7+7)%7;
}

void prepare() {
    const int inverse[]{0,1,4,5,2,3,6};
    for (int n=0;n<50;++n) {
        choose[n][0]=1;
        for (int k=1;k<=n && k<10;++k) choose[n][k]=choose[n-1][k-1]+choose[n-1][k];
    }
    int label=0;
    for (int v=0;v<49;++v) if (v!=0 && v!=7 && v!=1) point_index[v]=label++;
    for (int b=0;b<49;++b) for (int c=0;c<49;++c) {
        int det=(b/7*(c%7)-b%7*(c/7)+49)%7;
        if (!det) {inverse_basis[b][c][0]=255;continue;}
        for (int u=0;u<49;++u) {
            int x=((u/7)*(c%7)-(u%7)*(c/7)+49)*inverse[det]%7;
            int y=((b/7)*(u%7)-(b%7)*(u/7)+49)*inverse[det]%7;
            inverse_basis[b][c][u]=7*x+y;
        }
    }
    int direction[49]{8};
    for (int u=1;u<49;++u) direction[u]=u/7?(u%7)*inverse[u/7]%7:7;
    int index=0;
    for (int a=0;a<8;++a) for (int b=a+1;b<8;++b)
      for (int c=b+1;c<8;++c) for (int d=c+1;d<8;++d) {
        int mask=256|(1<<a)|(1<<b)|(1<<c)|(1<<d);
        for (int i=0;i<49;++i) for (int j=0;j<49;++j)
            if ((mask>>direction[subtract_points(i,j)])&1) neighborhood[index][i]|=Word(1)<<j;
        ++index;
    }
    for (int mask=0;mask<512;++mask) for (int j=0;j<9;++j)
        if ((mask>>j)&1) packed_degrees[mask]|=Word(1)<<(4*j);
}

using Sums = std::array<std::vector<Word>,10>;

Sums partial_sums(const std::vector<Word>& columns, int begin, int end, int weight) {
    Sums sums;
    sums[0].push_back(0);
    for (int j=begin;j<end;++j) for (int k=std::min(weight,j-begin+1);k>0;--k)
        for (Word v:sums[k-1]) sums[k].push_back(v+columns[j]);
    return sums;
}

bool has_partner(const Nine& points, Word mask, int dirs) {
    Word eligible=0;
    for (int j=0;j<49;++j) if (std::popcount(neighborhood[dirs][j]&mask)==5)
        eligible|=Word(1)<<j;
    for (int t:points) {
        if (std::popcount(neighborhood[dirs][t]&eligible)<5) return false;
        if (std::popcount(~neighborhood[dirs][t]&eligible)<4) return false;
    }
    std::vector<Word> columns;
    while (eligible) {
        int v=std::countr_zero(eligible);
        eligible&=eligible-1;
        int code=0;
        for (int i=0;i<9;++i) if ((neighborhood[dirs][points[i]]>>v)&1) code|=1<<i;
        columns.push_back(packed_degrees[code]);
    }
    Word goal=five_per_row;
    int n=columns.size(), weight=9;
    if (n<18) {
        // Each row has between five and n-4 ones, so the sum has no nibble overflow.
        goal=std::accumulate(columns.begin(),columns.end(),Word(0))-goal;
        weight=n-9;
    }
    if (!weight) return !goal;
    auto left=partial_sums(columns,0,n/2,weight);
    auto right=partial_sums(columns,n/2,n,weight);
    for (int j=0;j<=weight;++j) {
        auto& bank=left[j];
        std::sort(bank.begin(),bank.end());
        for (Word v:right[weight-j])
            if (v<=goal && std::binary_search(bank.begin(),bank.end(),goal-v)) return true;
    }
    return false;
}

int subset_index(const std::array<int,6>& ids) {
    int key=0;
    for (int j=0;j<6;++j) key+=choose[ids[j]][j+1];
    return key;
}

int mark_images(const Nine& points, int key, std::vector<bool>& seen) {
    int stabilizer=0;
    for (int origin:points) {
        Nine offsets;
        std::transform(points.begin(),points.end(),offsets.begin(),[&](int x){return subtract_points(x,origin);});
        for (int v:offsets) for (int w:offsets) {
            auto& image=inverse_basis[v][w];
            if (image[0]==255) continue;
            std::array<int,6> ids;
            int count=0;
            for (int offset:offsets) {
                int x=image[offset];
                if (x!=0 && x!=1 && x!=7) ids[count++]=point_index[x];
            }
            std::sort(ids.begin(),ids.end());
            int target=subset_index(ids);
            seen[target]=true;
            if (target==key) ++stabilizer;
        }
    }
    return stabilizer;
}

int main() {
    prepare();
    std::vector<bool> seen(choose[46][6]);
    std::vector<int> remaining;
    for (int i=0;i<49;++i) if (i!=0 && i!=1 && i!=7) remaining.push_back(i);
    long long total=0;
    std::array<int,71> histogram{};
    for (int f=5;f<46;++f) for (int e=4;e<f;++e) for (int d=3;d<e;++d)
      for (int c=2;c<d;++c) for (int b=1;b<c;++b) for (int a=0;a<b;++a) {
        std::array<int,6> tail{a,b,c,d,e,f};
        int key=subset_index(tail);
        if (seen[key]) continue;
        Nine points{0,7,1};
        for (int j=0;j<6;++j) points[3+j]=remaining[tail[j]];
        int stabilizer=mark_images(points,key,seen);
        if (!stabilizer || 98784%stabilizer) throw std::runtime_error("invalid stabilizer");
        total+=98784/stabilizer;
        Word mask=0;
        for (int x:points) mask|=Word(1)<<x;
        std::vector<int> good;
        for (int m=0;m<70;++m) if (has_partner(points,mask,m)) good.push_back(m);
        ++histogram[good.size()];
        if (good.size()>=17) {
            std::cout<<mask<<" "<<good.size();
            for (int m:good) std::cout<<" "<<m;
            std::cout<<"\n";
        }
    }
    if (total!=2054455634) throw std::runtime_error("incomplete affine orbit census");
    std::cerr<<"Affine orbits "<<std::accumulate(histogram.begin(),histogram.end(),0)
             <<", labelled nine-sets "<<total<<"\n";
}
