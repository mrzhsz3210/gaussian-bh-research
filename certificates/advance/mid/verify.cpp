// K=5 three true nulls. Extends next/audit/strict.cpp to two helpers.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using I=int64_t;
constexpr int A=4096,L=16384,F=8;
constexpr I P=1LL<<30,Q=1LL<<27,E=P/16384;
struct Interval {I lo,hi;};
struct Data {
    I id,goal,invr,z[5],g[3][A/2+1],C[15][A+1];
    I pair(int p, int t) const {
        int i=p/5, j=p%5;
        if (i>j) swap(i,j);
        return C[5*i-i*(i+1)/2+j][t];
    }
    I cost(int m,int t) const { return g[m][min(t,A/2)]; }
};
static_assert(sizeof(Data)==8*(8+3*(1+A/2)+15*(A+1)));
I sine[A+1],cdf[8*L+1];
I cosine(int t) {return t>A/2?-sine[t-A/2]:sine[A/2-t];}
struct Box {int a,b,c;};
struct Coef {int pos,coeff;};
vector<Coef> sums[F];
int changes[3][F][25][2];
bool active[5][5][5];
int split[3][F][25][6];
int score(int which,int i,int j,int k) {
    if(max({i,j,k})>6) return 0;
    int u[]={i,j,k};
    if(which==0) {
        int best=0;
        for(int h=1;h<=3;++h)for(int m=0;m<=2;++m)
            if((i<=h+m)+(j<=h+m)+(k<=h+m)>=h)best=max(best,60*h/(h+m));
        return best;
    }
    if(which==7) return (k==6)*(-20*(i<=3 && j<=3)-60*(i==4 && (j==3 || j==4)));
    int h=(which-1)%3, l=u[(h+1)%3], m=u[(h+2)%3];
    return -60*(u[h]==1+2*(which>=4) && l>=5 && m>=5 && (l==6 || m==6));
}
void init() {
    for(int f=0; f<F; ++f) {
        for(int i=1;i<=6;++i)for(int j=1;j<=6;++j)for(int k=1;k<=6;++k) {
            int v=0;
            for(int a:{0,1})for(int b:{0,1})for(int c:{0,1})
                v+=(1-2*((a+b+c)%2))*score(f,i+a,j+b,k+c);
            if(v) {
                int pos=36*(i-1)+6*(j-1)+k-1;
                assert(pos!=215);
                sums[f].push_back({pos,v});
                if(max({i,j,k})<=5) active[i-1][j-1][k-1]=true;
            }
        }
        for(int e=0;e<3;++e)for(int p=0;p<25;++p)for(int h=1;h<=6;++h) {
            auto value=[&](int a,int b) {
                int v[3];
                v[e]=1+p/5+a; v[(e+1)%3]=1+p%5+b; v[(e+2)%3]=h;
                return score(f,v[0],v[1],v[2]);
            };
            int v=value(0,0)+value(1,1)-value(0,1)-value(1,0);
            split[e][f][p][h-1]=v;
            auto &r=changes[e][f][p];
            r[0]=max(r[0],v); r[1]=max(r[1],-v);
        }
    }
}
struct Edge {
    I side[3][F],pos=0,neg=0,lo,hi,move[25][2][4];
    Edge(const Data &d,int start,int step,bool endpoint) {
        int mid=start+(endpoint?0:step/2),end=start+step;
        lo=cosine(end)-1;hi=cosine(start)+1;
        for(int p=0;p<25;p++) for(int j=0;j<2;j++)for(int k=0;k<4;k++){
            int dir=j?end-mid:start-mid;
            assert(dir%4==0);
            int ix=mid+dir*(k+1)/4;
            move[p][j][k]=abs(d.pair(p,ix)-d.pair(p,mid))+E;
        }
        for(int p:{3,4}) {
            if(start<A/2) pos+=d.pair(p,start)+d.pair(p+5,start)-d.pair(p+10,end)+3*E;
            else neg+=d.pair(p+10,start)-d.pair(p+5,end)-d.pair(p,end)+3*E;
        }
        for(int e=0;e<3;++e)for(int f=0;f<F;++f) {
            I dn=0,up=0;
            for(int p=0;p<25;++p) {
                if(!endpoint) dn+=changes[e][f][p][0]*(d.pair(p,start)-d.pair(p,mid)+E);
                up+=changes[e][f][p][1]*(d.pair(p,mid)-d.pair(p,end)+E);
            }
            side[e][f]=max(dn,up);
        }
    }
};
I root(I n) {
    if(!n) return 0;
    I v=I(1)<<((65-__builtin_clzll(n))/2);
    while(true) {
        I t=(v+n/v)/2;
        if(t>=v) return v;
        v=t;
    }
}
struct Normal {
    I small,large;
    Normal()=default;
    Normal(I a,I b,I base,I top) {
        assert(base<=a && a<=b && b<=top);
        auto h=[&](I p){return (p-base)*(top-p);};
        auto f=[](I p){return Q*Q-p*p;};
        I hl=max(I(0),min(h(a),h(b))/Q-32);
        I fl=max(I(0),min(f(a),f(b))/Q-32);
        I hu=h(clamp((base+top)/2,a,b))/Q+32;
        I fu=f(clamp(I(0),a,b))/Q+32;
        small=root(hl*fl); large=root(hu*fu)+1;
        assert(large>small);
    }
    I lower(I u) const {
        // Bound Phi(u/sigma) below, for small <= sigma <= large, sigma>0.
        if(u>=0) return cdf[min(8*I(L),u*L/large)]-1;
        if(-u>=8*small) return 0;
        return max(I(0),P-cdf[(-u*L+small-1)/small]-1);
    }
};
struct Tight {
    I adjust[7]={};
    static I sqlo(I a,I b){return a<=0&&b>=0?0:min(a*a,b*b);}
    static I sqhi(I a,I b){return max(a*a,b*b);}
    Tight(const Data&d,const Edge**e,int x){
        const Edge& a=*e[x],&b=*e[(x+1)%3],&c=*e[(x+2)%3];
        auto mul=[](I x,I y,I z,I w){
            return Interval{min({x*z,x*w,y*z,y*w})/Q-1,max({x*z,x*w,y*z,y*w})/Q+1};
        };
        I fl=Q-sqhi(a.lo,a.hi)/Q-1,fh=Q-sqlo(a.lo,a.hi)/Q+1;
        auto u=mul(a.lo,a.hi,b.lo,b.hi),v=mul(a.lo,a.hi,c.lo,c.hi);
        u={c.lo-u.hi,c.hi-u.lo}; v={b.lo-v.hi,b.hi-v.lo};
        I gl=Q-sqhi(b.lo,b.hi)/Q-1,gh=Q-sqlo(b.lo,b.hi)/Q+1;
        fl=max(I(0),fl);gl=max(I(0),gl);
        I dl=max(I(0),(fl*gl-sqhi(u.lo,u.hi))/Q-1);
        I dh=max(I(1),(fh*gh-sqlo(u.lo,u.hi))/Q+1);
        Normal norm;
        norm.small=root(fl*dl);norm.large=root(fh*dh)+1;
        Interval zi[5],zj[5],zk[5];
        for(int i=0;i<5;++i){
            I z=d.z[i];
            zi[i]=mul(u.lo,u.hi,z-1,z+1);zj[i]=mul(v.lo,v.hi,z-1,z+1);
            zk[i]=mul(fl,fh,z-1,z+1);
        }
        constexpr I S=1024;
        I side[7][2][4]={};
        for(int p=0;p<25;++p){
            I l=zi[p/5].lo+zj[p%5].lo,h=zi[p/5].hi+zj[p%5].hi;
            I lo[5],hi[5];
            for(int k=0;k<5;++k){
                lo[k]=norm.lower(zk[k].lo-h)/(P/S); hi[k]=S-norm.lower(l-zk[k].hi)/(P/S);
            }
            for(int f=0;f<7;++f){
                auto t=split[x][f][p];
                I n=S*t[5],m=n;
                for(int k=0;k<5;++k){
                    int r=t[k]-t[k+1];
                    n+=r*(r>=0?lo[k]:hi[k]);m+=r*(r>=0?hi[k]:lo[k]);
                }
                n=max(n,-S*changes[x][f][p][1]);m=min(m,S*changes[x][f][p][0]);
                auto add=[&](int j,I w){
                    for(int i=0;i<4;i++){
                        I q=w>=0?a.move[p][j][i]:i?a.move[p][j][i-1]-2*E:0;
                        side[f][j][i]+=w*q;
                    }
                };
                add(0,m);add(1,-n);
            }
        }
        for(int f=0;f<7;++f){
            for(auto&t:side[f])for(I r:t)adjust[f]=max(adjust[f],(r+S-1)/S);
            adjust[f]=min(adjust[f],a.side[x][f]);
        }
    }
};
struct Row {
    const Data &d;
    int pos;
    I u,v,base,top;
    Interval T[216]{};
    Row(const Data &data,int x,int y,int end):d(data),pos(end),u(cosine(x)),
        v(cosine(y)),base(cosine(end)),top(cosine(y-x)) {
        const I *z=d.z;
        for(int i=0;i<=5;++i)for(int j=0;j<=5;++j)for(int k=0;k<=5;++k) {
            auto &r=T[36*i+6*j+k];
            if((i==5)+(j==5)+(k==5)>=2) {
                I w=P*(1+min({i,j,k}));
                r={w,w}; // all-sixth coefficient is zero
            } else if(i==5||k==5) {
                I w=i==5?d.pair(j*5+k,y):d.pair(i*5+j,x);
                r={w-E,w+E};
            } else if(j!=5 && active[i][j][k]) {
                I b=d.pair(5*i+k,end);
                I a=d.pair(5*i+j,x)+d.pair(5*j+k,y)-P*(j+1);
                I h=sine[y]*z[i]+sine[x]*z[k];
                I sign=sine[end]*z[j]+(x+y>A?h:-h);
                if(x+y>A) {b+=a+d.invr-P*(i+k+2); a=0;}
                I l=sign>16*Q?b:sign< -16*Q?a:min(a,b);
                I t=sign>16*Q?b:sign< -16*Q?a:max(a,b);
                r={l-4*E-1,t+4*E+1};
            }
        }
    }
    void move(int to,int stride) {
        const I *z=d.z;
        while(pos>to) {
            int prev=pos;
            pos-=stride;
            I a=cosine(prev),b=cosine(pos),m=(a+b)/2,w=(b-a)/2;
            Normal phi(a,b,base,top);
            for(int i=0;i<5;++i)for(int k=0;k<5;++k) {
                I mass=d.pair(i*5+k,pos)-d.pair(i*5+k,prev);
                assert(0<=mass && mass<=5*P);
                if(!mass) continue;
                I lambda=v*z[i]+u*z[k];
                I eta=(u-v*m/Q)*z[i]+(v-u*m/Q)*z[k];
                for(int j=0;j<5;++j) if(active[i][j][k]) {
                    I mid=((Q-m*m/Q)*z[j]-eta)/Q;
                    I rad=w*((abs(lambda-2*m*z[j])+w*abs(z[j]))/Q)/Q+256;
                    I p=phi.lower(mid-rad),q=P-phi.lower(-mid-rad);
                    auto &r=T[36*i+6*j+k];
                    r.lo+=mass*p/P;
                    r.hi+=(mass*q+P-1)/P;
                }
            }
        }
        assert(pos==to);
        for(int i=0;i<5;++i)for(int k=0;k<5;++k) {
            I x=d.pair(i*5+k,to); T[36*i+30+k]={x-E,x+E};
        }
    }
    I score_upper(int f) const {
        I v=0;
        for(auto t:sums[f]) v+=t.coeff*(t.coeff<0?T[t.pos].lo:T[t.pos].hi);
        return v;
    }
};
struct Compare {
    const Data &d;
    int theta[3];
    I one[3],two,need;
    struct Arm{
        int i,l=0,r=A/2;
        void lower(int *theta,int *t)const{
            int j=(i+1)%3,k=(i+2)%3;
            t[i]=l;t[j]=max(l,theta[i]-r);t[k]=max(l,theta[k]-r);
        }
    };
    int floor;
    I limit[3][5];
    struct Directions {
        int t[5][3]; int n=0;
        void put(int i,int a,int b,int c){
            auto p=t[n++];p[i]=a;p[(i+1)%3]=b;p[(i+2)%3]=c;
        }
    };
    static int angle(I cosup){
        int lo=0,hi=A/2;
        while(hi-lo>1){
            int m=(lo+hi)/2;
            if(cosine(m)-1>=cosup)lo=m;else hi=m;
        }
        return lo;
    }
    Directions split(const Arm &x){
        int t[3];x.lower(theta,t);
        int i=x.i,j=(i+1)%3,k=(i+2)%3;
        I s=2*Q;
        for(int h=0;h<5;++h) s=min(s,limit[i][h]-(cosine(x.r)-1)*h);
        int m=angle((s+2)/2);
        Directions d{};
        if(m<=max(t[j],t[k]))d.put(i,x.l,t[j],t[k]);
        else{
            d.put(i,x.l,m,m);
            for(int b=0;b<2;++b){
                for(int nr=0;nr<2;++nr){
                    int lo=t[b?j:k];
                    int start=lo+(m-lo)*nr/2,end=lo+(m-lo)*(nr+1)/2;
                    int other=max(m,angle(s-cosine(end)+1));
                    d.put(i,x.l,b?start:other,b?other:start);
                }
            }
        }
        return d;
    }
    bool fit(int *a,int *c) {
        I loss=3*max(I(0),two-60*(d.cost(2,a[0])+d.cost(2,c[0])));
        for(int i=0;i<3;++i) {
            I u=60*d.cost(0,a[i]),v=60*d.cost(0,c[i]);
            I r=60*d.cost(1,a[i]),s=60*d.cost(1,c[i]);
            I p=one[i];
            loss+=max({I(0),p-min({u+r,v+s,r+s}),2*p-u-v-2*(r+s),5*p-7*(u+v)-2*(r+s)});
        }
        return loss>=need;
    }
    bool angles(Arm x,Arm y) {
        int a[3],c[3];x.lower(theta,a);y.lower(theta,c);
        if(fit(a,c))return true;
        if(x.r-x.l<=A/16&&y.r-y.l<=A/16){
            auto p=split(x),q=split(y);
            bool ok=true;
            for(int r=0;r<p.n&&ok;++r)for(int s=0;s<q.n&&ok;++s)ok=fit(p.t[r],q.t[s]);
            if(ok)return true;
        }
        if(x.r-x.l<y.r-y.l)swap(x,y);
        if(x.r-x.l<=floor)return false;
        int m=(x.l+x.r)/2;
        return angles(y,{x.i,x.l,m})&&angles(y,{x.i,m,x.r});
    }
    bool pass(const Row &s,const Edge &a,const Edge &b,const Edge &c) {
        const Edge *e[]={&a,&b,&c};
        I w[8]={};for(int f=0;f<8;++f)w[f]=s.score_upper(f);
        if(w[0]+a.side[0][0]+b.side[1][0]+c.side[2][0]<=60*d.goal)return true;
        for(int x=0;x<3;++x){
            Tight t(d,e,x);for(int f=0;f<7;++f)w[f]+=t.adjust[f];
            w[7]+=e[x]->side[x][7];
        }
        auto up=[&](int f){return w[f];};
        need=6*(up(0)-60*d.goal);
        if(need<=0)return true;
        for(int i=0;i<3;++i) {
            int k=(i+2)%3;
            one[i]=max(-up(1+i)-60*(e[i]->neg+e[k]->neg),
                       -up(4+i)-60*(e[i]->pos+e[k]->pos));
        }
        two=-up(7)-60*P;
        for(int i=0;i<3;++i){
            const auto&b=*e[(i+1)%3];
            for(I h=0;h<5;++h)
                limit[i][h]=root(max(I(0),(2+h*h)*Q*Q+2*Q*(b.hi+h*(e[i]->hi+e[(i+2)%3]->hi))))+1;
        }
        for(int i=0;i<3;++i)for(int j=i;j<3;++j)if(!angles({i},{j}))return false;
        return true;
    }
};
bool verify(const Data &d) {
    vector<Box> candidates;
    for(int a=0;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)
        if(c<=a+b+1 && a+b+c<=63)candidates.push_back({a,b,c});
    I total=0;
    for(int n=32;n<=512;n*=2) {
        total+=candidates.size();
        int step=A/n;
        vector<Edge> middle,endpoint;
        for(int i=0;i<n;++i) {
            middle.emplace_back(d,i*step,step,false); endpoint.emplace_back(d,i*step,step,true);
        }
        vector<Box> next;
        sort(candidates.begin(),candidates.end(),[](Box x,Box y) {
            if(x.a!=y.a) return x.a<y.a;
            if(x.b!=y.b) return x.b<y.b;
            return x.c>y.c;
        });
        auto it=candidates.begin();
        while(it!=candidates.end()) {
            int a=it->a,b=it->b,limit=min(a+b+1,2*n-1-a-b);
            Row s(d,a*step+step/2,b*step+step/2,limit*step);
            while(it!=candidates.end()&&it->a==a&&it->b==b) {
                int c=(it++)->c;
                bool edge=c==limit;
                s.move(c*step+(edge?0:step/2),min(A/512,step/8));
                Compare t{d,{a*step,b*step,c*step},{},0,0,step/8,{}};
                if(t.pass(s,middle[a],middle[b],edge?endpoint[c]:middle[c])) continue;
                for(int i:{a*2,a*2+1})for(int j:{b*2,b*2+1})for(int k:{c*2,c*2+1})
                    if(i<=j&&j<=k&&k<=i+j+1&&i+j+k<4*n) next.push_back({i,j,k});
            }
        }
        if(next.empty()) {
            #pragma omp critical
            cout<<"OK "<<d.id<<" "<<n<<" "<<total<<" "<<d.goal<<endl;
            return true;
        }
        candidates.swap(next);
    }
    #pragma omp critical
    cout<<"FAILED "<<d.id<<" "<<candidates.size()<<endl;
    return false;
}
int main() {
    ifstream f("inputs.bin",ios::binary);
    auto read=[&](auto &v){f.read(reinterpret_cast<char*>(&v),sizeof(v));assert(f);};
    I len;read(len);assert(len==209);read(sine); read(cdf); init();
    vector<Data> input(len);
    for(int j=0;j<len;++j) {read(input[j]);assert(input[j].id==j+1);}
    assert(f.peek()==EOF && cdf[8*L]==P);
    int bad=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:bad)
    for(int j=0;j<len;++j)bad+=!verify(input[j]);
    return bad;
}
