// Four tests. Based on the exact same interval subdivision as night/low/bound.cpp.
#include "../../night/low/copula.hpp"
#include <iostream>
#include <memory>
#include <string>
#include <iomanip>
#include <ctime>
constexpr I S=600000, unit=S*P, EPS=unit/25000;
constexpr I NEG=-200000*unit;
struct Max {
    I best=NEG;
    int left=-1,level=-1;
    void update(I v,int j,int x){
        if(v>best){best=v;level=j;left=x;}
    }
};
template<int D>
struct Price:Max{
    I p[2][D];
    void load(istream& f){
        for(auto& u:p){
            I norm=0;
            for(auto& v:u){f>>v;assert(f&&abs(v)<1000000000);norm+=abs(v);}
            assert(norm<2000000000);
        }
    }
    I value(const array<int,D>& a,const array<int,D>& b,int neg)const{
        I z=0;
        for(int j=0;j<D;j++)z+=p[neg][j]*(p[neg][j]>0?b[j]:a[j]);
        return z;
    }
    template<class F>void solve(int l,int r,int lev,int col,I add,int neg,F fun){
        struct Node{array<int,D> low,high;};
        auto fixed=[&](int x){
            Node y{fun(x,false),fun(x,true)};
            update(add+value(y.low,y.high,neg),lev,col);
            return y;
        };
        auto visit=[&](auto&& self,int a,int b,const Node& u,const Node& v)->void{
            I z=add+value(u.low,v.high,neg);
            if(z<=best+EPS)return;
            if(b-a<=1){
                update(z,lev,col);
                return;
            }
            int c=(a+b)/2;
            Node w=fixed(c);
            self(self,a,c,u,w);self(self,c,b,w,v);
        };
        if(l>r)return;
        Node a=fixed(l),b=fixed(r);
        visit(visit,l,r,a,b);
    }
};
struct Edge:Price<15>{
    int l,r;
    void check(int j,const Truth& a,const Truth& b){
        solve(P-r*(P/100),P-l*(P/100),j,0,0,0,[&](int g,bool up){
            return (up?b:a).positive(g,up);
        });
        if(r>=98){
            solve(0,P,j,-1,0,1,[&](int g,bool up){
                return (up?b:a).negative(g,up);
            });
        }
    }
};
struct Gate:Price<5>{
    I nu;
    void check(int j,int k,int r,const Door& a,const Door& b){
        I payment=nu*min<I>(b.t,12*P);
        I w=0,s=0,mx=0;
        for(int i=4;i>=0;i--){w+=p[1][i];s+=w;mx=max(mx,s);}
        int prob=b.t>=100000LL*P?P:int(min<double>(P,b.h*b.t/(1-4*b.h)+2));
        update(mx*prob+payment,j,-2);
        int l=max(0,int(a.h*a.t*r)-2),h=int(min<I>(r*P,b.t));
        solve(l,h,j,k,payment,0,[&](int g,bool up){
            auto u=a.image(g,r,false,up);
            auto v=b.image(g,r,true,up);
            for(int i=1;i<=5;i++)if(i!=r&&((i>r)==up))u[i-1]=v[i-1];
            return u;
        });
    }
};
struct Row{
    string key;
    int a,b,l,r;
    I constant;
    vector<Edge>E;
    vector<Gate>G;
    void load(istream& f,int n){
        int e,d;
        f>>a>>b>>l>>r>>constant>>e>>d;
        assert(f&&0<=a&&a<b&&b<=50000&&0<=l&&l<r&&r<=1000000);
        assert(0<e&&e<=3&&0<d&&d<=2&&abs(constant)<1000000000);
        a=a*n/10000;b=(b*n+9999)/10000;
        E.resize(e);G.resize(d);
        for(auto& t:E){f>>t.l>>t.r;assert(0<=t.l&&t.l<=t.r&&t.r<=100);t.load(f);}
        for(auto& t:G){f>>t.nu;assert(t.nu>=0&&t.nu<100000000);t.load(f);}
    }
    I report(){
        I total=constant*P;
        cout<<key;
        auto print=[&](Max& v){
            assert(v.best>NEG);
            cout<<' '<<v.best+EPS<<'@'<<v.level<<','<<v.left;
            total+=v.best+EPS;
        };
        for(auto& t:E)print(t);
        for(auto& t:G)print(t);
        cout<<' '<<total<<' '<<fixed<<setprecision(9)<<double(total)/unit<<endl;
        return total;
    }
};
int main(int argc,char**argv){
    assert(argc==3||argc==4);
    Table T;
    init();
    T.load(argv[1]);
    ifstream f(argv[2]);
    vector<Row> rows;
    string key;
    while(f>>key){
        Row r;r.key=key;
        r.load(f,T.n);
        if(argc==3||r.key.rfind(argv[3],0)==0)rows.push_back(r);
    }
    assert(f.eof()&&!rows.empty());
    auto a=make_unique<Truth>(),b=make_unique<Truth>();
    auto lo=make_unique<Door>(),hi=make_unique<Door>();
    // If d_i <= 0 for i>1 then positive gate prices are bounded at h=0 and t=l,
    // after matching g=C(1,t). All negative-correlation suffixes cost at most one.
    for(auto& r:rows)if(r.r==1000000){
        if(r.l==0){
            for(auto& t:r.G){
                assert(t.nu==0);
                for(auto& price:t.p)for(auto x:price)assert(x==0);
                t.update(0,0,0);
            }
            continue;
        }
        int index=lower_bound(T.knots.begin(),T.knots.end(),r.l*(P/10))-T.knots.begin();
        assert(T.knots.at(index)==r.l*(P/10));
        lo->make(T,T.z[0],index);
        hi->make(T,T.z[0],T.K);
        for(auto& t:r.G){
            for(int i=1;i<5;i++)assert(t.p[0][i]<=0);
            t.check(0,index,1,*lo,*hi);
        }
    }
    for(int j=0;j<5*T.n;j++){
        vector<Row*> work;
        for(auto& r:rows)if(r.a<=j&&j<r.b)work.push_back(&r);
        if(work.empty())continue;
        a->make(T,T.z[j]);
        b->make(T,T.z[j+1]);
        for(auto r:work)for(auto& t:r->E)t.check(j,*a,*b);
        for(int k=0;k<=T.K;k++){
            I x=k?T.knots[k-1]:0,y=k<T.K?T.knots[k]:100000LL*P;
            vector<Row*> tasks;
            for(auto p:work)if(p->r!=1000000&&x<p->r*I(P/10)&&y>p->l*I(P/10))tasks.push_back(p);
            if(tasks.empty())continue;
            lo->make(T,T.z[j],k-1);
            hi->make(T,T.z[j+1],k);
            int r=k==T.K?1:min<I>(4,max<I>(1,(x+y+P)/(2*P)));
            for(auto p:tasks)for(auto& t:p->G)t.check(j,k,r,*lo,*hi);
        }
        if(j%10==0)cerr<<"panel "<<j<<" cpu "<<clock()/double(CLOCKS_PER_SEC)<<endl;
    }
    I worst=NEG;
    for(auto& r:rows)worst=max(worst,r.report());
    cerr<<"count "<<rows.size()<<" max "<<worst<<" target "<<15*unit/4<<endl;
    return worst>=15*unit/4;
}
