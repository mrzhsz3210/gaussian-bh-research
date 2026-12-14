// Positive angular path for a standardized bivariate Gaussian rectangle.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <limits>
#include <cmath>
#include <vector>
using namespace std;
using I=int64_t;
static_assert(numeric_limits<double>::is_iec559 && sizeof(int)==4);
constexpr int P=10000000, N=128, L=33*N, Q=65536;
constexpr int PAD=15;
constexpr double err=1.e-6;
double ef[1281];
struct Coef {double n,a,b;};
struct Level {
    double h,lambda,s;
    vector<array<Coef,5>> coeff;
};
struct Table{
    int n,f,K;
    vector<int> knots;
    vector<Level> z;
    void load(const char* path){
        ifstream in(path,ios::binary);
        auto rd=[&](auto* p,int count){in.read((char*)p,count*sizeof(*p));assert(in);};
        rd(&n,1);rd(&f,1);rd(&K,1);
        assert(n>0&&f>0&&K>0&&K<50000&&P%(100*f)==0);
        knots.resize(K);rd(knots.data(),K);
        for(int i=0;i<K;i++){
            assert(knots[i]>0 && (i==0||knots[i]*(P/(100*f))>knots[i-1]));
            knots[i]*=P/(100*f);
        }
        rd(ef,1281);
        z.resize(5*n+1);
        for(auto& h:z){
            rd(&h.h,1);rd(&h.lambda,1);rd(&h.s,1);
            h.coeff.resize(K);rd(h.coeff.data(),K);
        }
        assert(in.peek()==EOF);
    }
};
inline double expneg(double v){
    if(v>=40)return 0;
    int j=int(v*32);
    double t=j/32.-v;
    return ef[j]*(1+t*(1+t/2*(1+t/3*(1+t/4*(1+t/5*(1+t/6*(1+t/7*(1+t/8))))))));
}
double stepw[L+1], squarew[2*L+1];
void init(){
    for(int i=0;i<=2*L;i++){
        double s=ldexp(1.,i/(2*N)-28)/N;
        double w=s*(N+(i%(2*N))*.5);
        squarew[i]=w*w;
        stepw[i/2]=s;
    }
}
struct Curve{
    double f[2*L+1],val[L+1];
    void make(double mass,double lambda,Coef c){
        for(int j=0;j<=2*L;j++){
            double u=squarew[j];
            f[j]=c.n*expneg(c.a*u+c.b/u)/(1+lambda*u);
        }
        val[0]=mass;
        for(int j=0;j<L;j++)
            val[j+1]=val[j]-stepw[j]*((f[2*j]+4*f[2*j+1]+f[2*j+2])/6);
    }
    double at(int k) const {
        int i=k/Q;
        if(k%Q==0)return val[i];
        double t=(k%Q)/double(Q);
        double a=f[2*i],b=f[2*i+1],c=f[2*i+2];
        return val[i]-stepw[i]*t*(a+t*((-3*a+4*b-c)/2+t*(2*a-4*b+2*c)/3));
    }
    int bound(int k,int top,bool upper) const {
        if(k<0)return top;
        if(k>L*Q)return 0;
        int y=int(P*at(k));
        return clamp(y+(upper?PAD:-PAD),0,top);
    }
    // Find a point with rectangle at least g, or one with rectangle at most g.
    // The bisection only keeps endpoints on the required sides.
    int inverse(int g,bool above) const {
        double center=g/double(P)+(above?err:-err);
        if(val[0]<center)return above?-1:0;
        if(val[L]>=center)return above?L*Q:L*Q+1;
        int a=0,b=L;
        while(b-a>1){
            int k=(a+b)/2;
            if(val[k]>=center)a=k;else b=k;
        }
        a*=Q;b*=Q;
        while(b-a>1){
            int k=(a+b)/2;
            if(at(k)>=center)a=k;else b=k;
        }
        return above?a:b;
    }
};
struct Truth{
    double h,s;
    array<Curve,15> curves;
    void make(const Table& T,const Level& Z){
        h=Z.h;s=Z.s;
        int k=0;
        for(int i=1;i<=5;i++){
            int t=lower_bound(T.knots.begin(),T.knots.end(),i*P)-T.knots.begin();
            assert(T.knots.at(t)==i*P);
            for(int j=i;j<=5;j++)curves[k++].make(i,Z.lambda,Z.coeff[t][j-1]);
        }
    }
    // g=C(1,1), increasing coordinates. Return upper or lower bound.
    array<int,15> positive(int g,bool upper) const {
        array<int,15> res;
        int w=curves[0].inverse(g,upper);
        int k=0;
        for(int i=1;i<=5;i++)for(int j=i;j<=5;j++){
            int lin=min(i*P,i*j*g);
            int a=curves[k].bound(w,i*P,upper);
            // Below independence use the extension C=ijg.
            if(g+1>=h*P)res[k]=upper?min(lin,a):max(g,a);
            else res[k]=lin;
            if(abs(g-h*P)<=1.)res[k]=upper?lin:min(lin,max(g,a));
            k++;
        }
        res[0]=g;
        return res;
    }
    // x=cot(theta/2) in [0,1], w=2/(m x). 
    array<int,15> negative(int x,bool upper) const {
        array<int,15> res{};
        if(!x||!s)return res;
        double w=s*P/x;
        int a=0,b=L*Q+1;
        double target=w*(upper?1-1e-12:1+1e-12);
        while(b-a>1){
            int k=(a+b)/2;
            double r=stepw[k/Q]*(N+((k/Q)%N)+(k%Q)/double(Q));
            if(r<target)a=k;else b=k;
        }
        for(int k=0;k<15;k++)res[k]=curves[k].bound(upper?a:b,5*P,upper);
        return res;
    }
};
struct Door{
    I t;
    double h;
    array<Curve,5> curves;
    void make(const Table& T,const Level& Z,int k){
        h=Z.h;
        t=k<0?0:k>=T.K?100000LL*P:T.knots[k];
        if(k>=0 && k<T.K)for(int j=0;j<5;j++)
            curves[j].make(min<double>(j+1,t/double(P)),Z.lambda,Z.coeff[k][j]);
    }
    // g=C(r,t). x>r grows with h,t. x<r decreases.
    array<int,5> image(int g,int r,bool higher,bool upper) const {
        array<int,5> res;
        int w=-1,v=-1;
        if(t && t<100000LL*P && g<=t && g+1>=h*r*t){
            if(upper) w=curves[r-1].inverse(g,true);
            if(!upper) v=curves[r-1].inverse(g,false);
        }
        for(int j=1;j<=5;j++){
            if(j==r){res[j-1]=g;continue;}
            if((j>r)!=(upper==higher)){res[j-1]=0;continue;}
            int top=j*P;
            int lin=(j*g+(upper?r-1:0))/r;
            if(t>=100000LL*P || (g+1<h*r*t && g<=t))res[j-1]=lin;
            else if(!t||g>t)res[j-1]=min(g,top);
            else{
                int b=curves[j-1].bound(upper?w:v,int(min<I>(top,t)),upper);
                if(upper)b=min(b,j>r?lin:g);
                else b=max(b,j>r?g:lin);
                if(abs(g-h*r*t)<=1.)b=upper?max(b,lin):min(b,lin);
                res[j-1]=b;
            }
        }
        return res;
    }

};



