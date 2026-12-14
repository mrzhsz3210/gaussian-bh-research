#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
using namespace std;
using I=int64_t;
constexpr int N=2048, M=11;
constexpr I S=10000000, goal=720*S-120000;
I costs[3*N+1][3],tab[2*N][3*M+1],checks=0;
struct Box {
    int l=0,h=N,k=1;
    Box sub(int side)const{
        int m=(l+h)/2; return {side?m:l,side?h:m,2*k+side};
    }
};
using Tri=array<Box,3>;
I charge(I p,int i,int j,int k) {
    if(p<=0)return 0;
    if(i>j)swap(i,j);
    if(j>k)swap(j,k);
    if(i>j)swap(i,j);
    I a=costs[i][0],b=costs[i][1],c=costs[i][2];
    I u=costs[k][0],v=costs[k][1],w=costs[k][2];
    I e=costs[j][0]+u,f=costs[j][1]+v,g=costs[j][2]+w;
    a+=e;b+=f;c+=g;
    return max({I(0),p-min(c,u+v+w),2*p-e-2*f-g,3*p-min(2*a+c,2*b+3*c),
        4*p-min({2*a+b+2*c,a+2*b+3*c,4*b+3*c,5*b+2*c,5*e+4*f+3*g}),
        5*p-min(a+6*b+3*c,3*a+2*b+3*c),7*p-5*a-10*b-3*c});
}
bool pass(const Tri&t) {
    auto a=tab[t[0].k],b=tab[t[1].k],c=tab[t[2].k];
    I target=1000*S;
    for(int i=0;i<M;++i)target=min(target,750*S+a[i]+b[M+i]+c[2*M+i]-goal);
    if(target<=0)return true;
    int lower[3][6];
    I p[3];
    for(int i=0;i<3;++i){
        int k=(i+2)%3,j=(i+1)%3;
        p[i]=S-S/500-tab[t[i].k][3*M]-tab[t[k].k][3*M];
        lower[i][i]=0;lower[i][j]=3*t[i].l;lower[i][k]=3*t[k].l;
        lower[i][i+3]=t[0].l;lower[i][j+3]=2*t[i].l;lower[i][k+3]=2*t[k].l;
    }
    for(int i=0;i<6;++i)for(int j=i;j<6;++j)for(int k=j;k<6;++k){
        I sum=0;
        for(int m=0;m<3;++m){
            auto v=lower[m];sum+=charge(p[m],v[i],v[j],v[k]);
        }
        if(10*sum<target)return false;
    }
    return true;
}
bool verify(Tri t) {
    auto [a,b,c]=t;
    if(a.l>b.h||b.l>c.h||c.l>a.h+b.h)return true;
    ++checks;
    if(pass(t))return true;
    int i=0;
    for(int j:{1,2})if(t[j].h-t[j].l>t[i].h-t[i].l)i=j;
    if(t[i].l+1==t[i].h) {
        cout<<"FAILED "<<a.l<<" "<<b.l<<" "<<c.l<<endl;return false;
    }
    for(int side:{0,1}){
        Tri sub=t;sub[i]=t[i].sub(side);
        if(!verify(sub))return false;
    }
    return true;
}
int main(){
    ifstream f("tail.bin",ios::binary);
    f.read((char*)costs,sizeof(costs));f.read((char*)tab[N],sizeof(tab)/2);
    assert(f&&f.peek()==EOF);
    for(int k=N-1;k>=1;--k)for(int j=0;j<=3*M;++j)tab[k][j]=max(tab[2*k][j],tab[2*k+1][j]);
    if(!verify(Tri{}))return 1;
    cout<<"PASS "<<checks<<endl;
}

