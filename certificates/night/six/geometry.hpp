// Exact longitudinal packing relaxation for four true nulls.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;
constexpr int N=121, G=11, S=1000000;
struct Data {
    int out[8][G][N],rem[5][2][N],low[2][N],F[N],layer[N],full[N];
};
static_assert(sizeof(Data)==4*(8*G+10+2+3)*N);
Data lut;
struct Cost {
    int core[5]{},remainder[5]{},third=0,psi=0,low=0,stand=0;
    void init(int i,int h,int g){
        for(int a=i;a<=min(i+h,N-1);++a){
            for(int j=0;j<5;++j){
                core[j]=max(core[j],lut.out[j][g/2][a]);
                remainder[j]=max(remainder[j],lut.rem[j][g%2][a]);
            }
            third=max(third,lut.out[5][g/2][a]);
            psi=max(psi,lut.out[6][g/2][a]);
            stand=max(stand,lut.out[7][g/2][a]);
            low=max(low,lut.low[g%2][a]);
        }
    }
};
Cost prices[2*G][N][8];
int gain(const Cost&a,const Cost&b,int cap=2*S,int left=2*S,int right=2*S){
    int l=2*S,r=2*S;
    for(int j=0;j<5;++j){
        l=min(l,a.core[j]+b.remainder[j]);
        r=min(r,b.core[j]+a.remainder[j]);
    }
    return min({left+a.remainder[0],right+b.remainder[0],l+r,a.psi+b.psi,cap+a.remainder[0]+b.remainder[0],
        a.stand+b.third+b.remainder[2],b.stand+a.third+a.remainder[2],
        min(333334,a.third+b.third)+min(a.low,b.low)});
}
int square(int x){return x*x;}
int dist(int x,int z){
    int t=x*x+z*z;
    int l=0,h=N;
    while(l+1<h){
        int m=(l+h)/2;
        if(m*m<=t)l=m;else h=m;
    }
    return l;
}
int projected(int l,int r,int z,int denominator){
    int v=0,h=N;
    const long long p=l*r;
    while(v+1<h){
        int m=(v+h)/2;
        if(1LL*(m*m-z*z)*denominator*denominator<=p*p)v=m;else h=m;
    }
    return v;
}
struct Cell {
    int x,z,side,i,h,j,k,ub,cap,left,right,u,v;
};
struct Node {int x,z,side,p;};
struct Geometry {
    int d,w,T;
    vector<Cell> cells;
    vector<Node> points;
    void geometry(int side){
        // Finite panel: T <= separation <= T+w. Last panel: separation >= 240.
        for(int x=-d;x<(side?120:T+w+d);x+=w)
            for(int z=d-w;z>=0;z-=w){
                int i=dist(max({0,x,-x-w}),z);
                int ih=dist(max(-x,x+w),z+w);
                int j=side?120:dist(max({0,x-T-w,T-x-w}),z);
                int jh=side?120:dist(max(T+w-x,x+w-T),z+w);
                assert(i<=ih&&ih-i<8&&j<=jh&&jh-j<8);
                int a=side?max(0,-x-w):max({0,-x-w,x-T-w});
                int m=max(i,j);
                int ub=min(lut.F[dist(a,z)],m?666667+(1020000+m-1)/m:833334);
                int u=dist(a,z),v=u,cap=lut.full[u],left=2*S,right=2*S;
                if(x>0&&T>x+w){
                    int r=T-x-w;
                    v=projected(x,r,z,x+r);u=projected(x,r,z,2*(x+r));
                    int p=projected(x,r,z,2*x+r),q=projected(x,r,z,x+2*r);
                    left=lut.layer[p]+lut.F[v]-lut.layer[v];
                    right=lut.layer[q]+lut.F[v]-lut.layer[v];
                    cap=lut.full[v];
                    ub=min(ub,lut.layer[u]+lut.F[v]-lut.layer[v]);
                }
                cells.push_back({x,z+w,side,i,ih-i,j,jh-j,ub,cap,left,right,u,v});
            }
    }

};
