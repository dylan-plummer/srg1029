// A schedule at infinity and a seven-cycle of schedules. The starter may
// have a threefold multiplier; enumerate all its equivariant edge labellings.
#include <algorithm>
#include <array>
#include <iostream>
#include <set>
#include <string_view>
#include <vector>
using namespace std;
using Perm=array<int,21>;
int main(int argc, char** argv){
 bool enumerate_all = argc == 2 && string_view(argv[1]) == "--all";
 if (argc > 1 && !enumerate_all) return 2;
 int edge[7][7]{},idx=0; array<int,21> masks{};
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){edge[i][j]=edge[j][i]=idx;masks[idx++]=(1<<i)|(1<<j);}
 Perm plus{},twice{};
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
  int e=edge[i][j];plus[e]=edge[(i+1)%7][(j+1)%7];twice[e]=edge[(2*i)%7][(2*j)%7];}
 array<array<int,3>,7> orb{};int n=0;bool used[21]={};
 for(int i=0;i<21;i++)if(!used[i]){int j=i;for(int k=0;k<3;k++){orb[n][k]=j;used[j]=1;j=twice[j];}n++;}
 if(n!=7)return 2;
 // Orbit classes of unordered object pairs under translation, then quotient by C3.
 int label[21][21]{};using Pair=array<int,2>;vector<array<Pair,7>> difference;vector<int> goal;
 for(int i=0;i<21;i++)for(int j=i+1;j<21;j++)if(!label[i][j]){
  array<Pair,7> list;int x=i,y=j;
  for(int k=0;k<7;k++){list[k]={x,y};int a=x,b=y;
   for(int h=0;h<3;h++){label[a][b]=label[b][a]=1;a=twice[a];b=twice[b];}
   x=plus[x];y=plus[y];
  }
  difference.push_back(list);goal.push_back(4-bool(masks[i]&masks[j]));
 }
 array<int,7> p{0,1,2,3,4,5,6};long long trials=0;array<long long,11> hist{};
 vector<Perm> central;
 array<int,7> s{0,1,2,3,4,5,6};
 do{
  bool ok=true;for(int i=0;i<7;i++)if(s[2*i%7]!=2*s[i]%7)ok=false;
  if(!ok)continue;Perm g{};for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)g[edge[i][j]]=edge[s[i]][s[j]];central.push_back(g);
 }while(next_permutation(s.begin(),s.end()));
 do{
  for(int sh=0;sh<2187;sh++){
   Perm v{};int a=sh;bool canon=true;
   for(int h=0;h<7;h++){int shift=a%3;a/=3;for(int k=0;k<3;k++)v[orb[h][k]]=orb[p[h]][(k+shift)%3];
    if(h==0){for(const auto &g:central)if(g[v[orb[0][0]]]<v[orb[0][0]]){canon=false;break;}if(!canon)break;}
   }
   if(!canon)continue;
   for(const auto &g:central){
    int i=0;while(i<21 && g[v[i]]==v[i])i++;
    if(i<21 && g[v[i]]<v[i]){canon=false;break;}
   }
   if(!canon)continue;
   trials++;
   int e=0,dist=0;
   for(const auto &cl:difference){int ct=0;for(auto [i,j]:cl)ct+=bool(masks[v[i]]&masks[v[j]]);
    dist+=ct!=goal[e++];}
   if(dist<(int)hist.size())hist[dist]++;
   if(!dist){
    cout<<"HIT"; for(int b:v)cout<<' '<<b;cout<<'\n';
    if(!enumerate_all)return 0;
   }
  }
 }while(next_permutation(p.begin(),p.end()));
 cout<<"starter classes "<<trials<<" independent difference counts "<<difference.size()<<" failures per starter";
 for(auto h:hist)cout<<' '<<h;cout<<'\n';
}
