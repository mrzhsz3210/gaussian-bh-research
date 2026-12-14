#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
using namespace std;
using I=int64_t;
#ifdef FINITE
constexpr int N=8192;
#else
constexpr int N=4096;
#endif
constexpr int P=197;
constexpr I S=10000000, T[4]={0,1,2,5}, goal=600*S-1200000;
I g[N+1][3], tab[2*N][P], initial[64], checks=0, visits=0;
struct Box {
    int l=0,h=N,k=1;
    Box sub(int side) const{
        int m=(l+h)/2;return {side?m:l,side?h:m,k*2+side};
    }
};
using Trip=array<Box,3>;
#ifdef FINITE
#include "finite.hpp"
#endif
struct Direction{
    int near,l,h;
    Direction sub(int side)const{
        int m=(l+h)/2;return {near,side?m:l,side?h:m};
    }
    void lower(const Trip &b,int *out)const{
        for(int j=0;j<3;j++){
            int k=min(j,near),m=max(j,near);
            int edge=k==m?0:b[m==k+1?k:2].l;
            out[j]=max(l,edge-h);
        }
    }
};
struct Test{
    I base[64],pair;
    bool cover(const Trip &b,Direction x,Direction y,int floor){
        ++visits;
        int a[3],c[3];x.lower(b,a);y.lower(b,c);
        I extra[3][4];
        for(int i=0;i<3;i++){
            auto u=g[a[i]],v=g[c[i]];
            I s=u[0]+v[0],r=u[1]+v[1];
            extra[i][0]=0;
            extra[i][1]=20*min({u[0]+u[1],v[0]+v[1],r});
            extra[i][2]=20*(s+2*r);
            extra[i][3]=20*(7*s+2*r);
        }
        I target=goal+max<I>(0,pair-60*(g[a[0]][2]+g[c[0]][2]));
        for(int i=0;i<64;i++)
            if(base[i]+extra[0][i/16]+extra[1][i/4%4]+extra[2][i%4]<=target)return true;
        if(x.h-x.l<y.h-y.l)swap(x,y);
        if(x.h-x.l<=floor)return false;
        return cover(b,y,x.sub(0),floor)&&cover(b,y,x.sub(1),floor);
    }
    bool check(const Trip &b,int size){
        auto u=tab[b[0].k],v=tab[b[1].k],w=tab[b[2].k];
        for(int i=0;i<64;i++)base[i]=initial[i]+u[i]+v[64+i]+w[128+i];
        if(base[0]<=goal||810*S+u[194]+v[195]+w[196]<=goal)return true;
#ifdef FINITE
        if(size<=N/16)improve(b,base);
        if(base[0]<=goal)return true;
#endif
        pair=-60*S-u[192]-w[193];
        for(int i=0;i<3;i++)for(int j=i;j<3;j++)
            if(!cover(b,{i,0,N/2},{j,0,N/2},max(1,size/4)))return false;
        return true;
    }
};
bool solve(Trip b){
    auto [a,x,c]=b;
    if(a.l>x.h||a.l>c.h||x.l>c.h||c.l>a.h+x.h)return true;
    int d=0,size=a.h-a.l;
    for(int i=1;i<3;i++)if(size<b[i].h-b[i].l){d=i;size=b[i].h-b[i].l;}
    Test t;
    checks++;
    if(t.check(b,size))return true;
    if(size==1){
        cout<<"Unresolved "<<a.l<<" "<<x.l<<" "<<c.l<<endl;return false;
    }
    for(int s:{0,1}){
        Trip k=b;k[d]=b[d].sub(s);
        if(!solve(k))return false;
    }
    return true;
}
int main(){
    ifstream f("table.bin",ios::binary);
    I info[2];f.read((char*)info,sizeof(info));assert(info[0]==N&&info[1]==S);
    f.read((char*)g,sizeof(g));f.read((char*)tab[N],sizeof(tab)/2);
#ifdef FINITE
    load(f);
#endif
    assert(f&&f.peek()==EOF);
    for(int j=N-1;j>=1;j--)for(int i=0;i<P;i++)tab[j][i]=max(tab[2*j][i],tab[2*j+1][i]);
    for(int k=0;k<64;k++)initial[k]=660*S-20*(S-2)*(T[k/16]+T[k/4%4]+T[k%4]);
    bool ok=solve(Trip{});
    cout<<(ok?"PASS":"FAIL")<<" "<<checks<<" truth boxes "<<visits<<" direction boxes"<<endl;
    return !ok;
}



