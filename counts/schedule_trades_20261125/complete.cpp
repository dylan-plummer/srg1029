// Complete a cyclic sheet of seven K7-edge labels using all exact difference counts.
#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
using namespace std;
using Sheet=array<int,7>;
using Schedule=array<Sheet,3>;
int edgeId[7][7],imask[21],crossGoal[3][3][7],domain[3][7];
int inside[3][4];
bool self(const Sheet &A,int p) {
    for(int d=1;d<4;d++){
        int hits=0;for(int j=0;j<7;j++)hits+=bool(imask[A[j]]&imask[A[(j+d)%7]]);
        if(hits!=inside[p][d])return false;
    }
    return true;
}
bool cross(const Sheet &A,const Sheet &B,int a,int b) {
    for(int d=0;d<7;d++){
        int hits=0;for(int j=0;j<7;j++)hits+=bool(imask[A[j]]&imask[B[(j+d)%7]]);
        if(hits!=crossGoal[a][b][d])return false;
    }
    return true;
}
void finish(const Sheet &A){
    unsigned left=(1u<<21)-1;
    for(auto x:A)left^=1u<<x;
    Sheet B;int candidates=0,hits=0;
    auto generate=[&](auto&& rec,int pos,unsigned available)->void{
        if(pos<7){
            for(unsigned mask=available; mask;mask&=mask-1){
                int x=countr_zero(mask);B[pos]=x;rec(rec,pos+1,available^(1u<<x));
            }
            return;
        }
        if(!self(B,1)||!cross(A,B,0,1))return;
        candidates++; Sheet C; int i=0;for(unsigned mask=available; mask;mask&=mask-1)C[i++]=countr_zero(mask);
        do{
            if(!self(C,2)||!cross(A,C,0,2)||!cross(B,C,1,2))continue;
            int out[21];for(int j=0;j<7;j++){out[domain[0][j]]=A[j];out[domain[1][j]]=B[j];out[domain[2][j]]=C[j];}
            cout<<"HIT";for(int x:out)cout<<' '<<x;cout<<'\n';hits++;
        }while(next_permutation(C.begin(),C.end()));
    };generate(generate,0,left);
    cerr<<"second sheets "<<candidates<<" completions "<<hits<<'\n';
}
int main(){
    int e=0;for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){edgeId[a][b]=edgeId[b][a]=e;imask[e++]=(1<<a)|(1<<b);}
    for(int t=0;t<3;t++)for(int j=0;j<7;j++)domain[t][j]=edgeId[j][(j+(1<<t))%7];
    for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int d=0;d<7;d++)crossGoal[a][b][d]=4-bool(imask[domain[a][0]]&imask[domain[b][d]]);
    for(int a=0;a<3;a++)for(int d=1;d<4;d++)inside[a][d]=crossGoal[a][a][d];
    string word;
    while(cin>>word){
        if(word!="SHEET")return 1;
        Sheet a;
        for(int& x:a)if(!(cin>>x) || x<0 || x>=21)return 1;
        finish(a);
    }
}
