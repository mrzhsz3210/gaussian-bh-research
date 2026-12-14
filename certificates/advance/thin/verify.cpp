// The tagged edge is e, with endpoints e and (e+1)%3.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using I=int64_t;
constexpr int A=16384,L=65536,F=12;
constexpr I P=1LL<<30,Q=1LL<<27,E=2048;
struct Interval {I lo,hi;};
struct Data {
    I z[5],C[15][A+1],w[15][A][2];
    I pair(int p, int t) const {
        int i=p/5, j=p%5;
        if (i>j) swap(i,j);
        return C[5*i-i*(i+1)/2+j][t];
    }
};
static_assert(sizeof(Data)==8*(5+15*(3*A+1)));
I sine[A+1],cdf[8*L+1];
I cosine(int t) {return t>A/2?-sine[t-A/2]:sine[A/2-t];}
struct Box {int a,b,c;};
struct Coef {int pos,coeff;};
vector<Coef> sums[F];
int changes[3][F][25][2];
bool active[5][5][5];
int split[3][F][25][6];
int mode,e,nrows,price[F][7][7][7];
I lambda[F],goal[F];
int score(int which,int i,int j,int k) {
    if(max({i,j,k})>6) return 0;
    int v[3]={i,j,k};
    int u=v[e],w=v[(e+1)%3];
    return price[which][min(u,w)][max(u,w)][v[(e+2)%3]];
}
void load(){
    ifstream f(mode ? "second.txt" : "first.txt");
    f>>nrows;
    assert(f&&1<=nrows&&nrows<=F);
    for(int t=0;t<nrows;++t){
        for(int i=1;i<=6;++i)for(int j=i;j<=6;++j)for(int k=1;k<=6;++k){
            int &v=price[t][i][j][k];
            f>>v;
            assert(f&&abs(v)<=300000);
        }
        f>>lambda[t]>>goal[t];
        assert(f&&abs(goal[t])<=1000000&&abs(lambda[t])<=300000&&price[t][6][6][6]==0);
    }
    f>>ws;assert(f.eof());
}
void init() {
    for(int f=0; f<nrows; ++f) {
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
    I side[3][F],lo,hi,w[25][2],distance[2];
    Edge(const Data &d,int start,int step,bool endpoint) {
        int mid=start+(endpoint?0:step/2),end=start+step;
        lo=cosine(end)-1;hi=cosine(start)+1;
        distance[0]=mid-start;distance[1]=end-mid;
        for(int p=0;p<25;++p){
            int i=min(p/5,p%5),j=max(p/5,p%5),idx=5*i-i*(i+1)/2+j;
            w[p][0]=100*65536;w[p][1]=0;
            for(int k=start;k<end;++k) {
                w[p][0]=min(w[p][0],d.w[idx][k][0]);
                w[p][1]=max(w[p][1],d.w[idx][k][1]);
            }
        }

        for(int e=0;e<3;++e)for(int f=0;f<nrows;++f) {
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
    I adjust[F]={};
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
        constexpr I S=P/65536;
        I side[F][2]={};
        for(int p=0;p<25;++p){
            I l=zi[p/5].lo+zj[p%5].lo,h=zi[p/5].hi+zj[p%5].hi;
            I lo[5],hi[5];
            for(int k=0;k<5;++k){
                lo[k]=norm.lower(zk[k].lo-h)/(P/S); hi[k]=S-norm.lower(l-zk[k].hi)/(P/S);
            }
            for(int f=0;f<nrows;++f){
                auto t=split[x][f][p];
                I n=S*t[5],m=n;
                for(int k=0;k<5;++k){
                    int r=t[k]-t[k+1];
                    n+=r*(r>=0?lo[k]:hi[k]);m+=r*(r>=0?hi[k]:lo[k]);
                }
                n=max(n,-S*changes[x][f][p][1]);m=min(m,S*changes[x][f][p][0]);
                side[f][0]+=m*a.w[p][m>=0];
                side[f][1]-=n*a.w[p][n<=0];
            }
        }
        for(int f=0;f<nrows;++f){
            for(int j=0;j<2;++j){
                I r=side[f][j],den=a.distance[j]?A/a.distance[j]:0;
                if(r>0&&den>0)adjust[f]=max(adjust[f],(r+den-1)/den);
            }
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
                if(x+y>A) {b+=a+100*P-P*(i+k+2); a=0;}
                I l=sign>16*Q?b:sign< -16*Q?a:min(a,b);
                I t=sign>16*Q?b:sign< -16*Q?a:max(a,b);
                r={l-4*E-8,t+4*E+8};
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
I maxima[F];
bool pass(const Row &row,const Edge &a,const Edge &b,const Edge &c) {
    const Edge *e[]={&a,&b,&c};
    I base[F],upper[F],quick[F];
    bool tight=false;
    for(int f=0;f<nrows;f++){
        I rho=lambda[f]>=0?a.hi+b.hi+c.hi:a.lo+b.lo+c.lo;
        base[f]=3*row.score_upper(f)+100*lambda[f]*(P/Q)*rho;
        quick[f]=base[f]+3*(a.side[0][f]+b.side[1][f]+c.side[2][f]);
        tight|=quick[f]>=3*P*goal[f];
        upper[f]=base[f];
    }
    if(tight)for(int x=0;x<3;x++){
        Tight t(row.d,e,x);
        for(int f=0;f<nrows;f++)upper[f]+=3*t.adjust[f];
    }
    for(int f=0;f<nrows;f++)if((tight?upper[f]:quick[f])>=3*P*goal[f])return false;
    #pragma omp critical
    for(int f=0;f<nrows;f++)maxima[f]=max(maxima[f],tight?upper[f]:quick[f]);
    return true;
}
bool verify(const Data &d) {
    vector<Box> candidates;
    fill(begin(maxima),end(maxima),INT64_MIN);
    for(int a=0;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)
        if(c<=a+b+1 && a+b+c<=63){
            int indices[3]={a,b,c};
            if(mode ? (a>=3 && indices[e]>=5) : (a<2 && b>=3 && c>=5)) candidates.push_back({a,b,c});
        }
    I total=0;
    for(int n=32;n<=8192;n*=2) {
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
        vector<int> ends{0};
        for(int i=1;i<int(candidates.size());++i)
            if(candidates[i].a!=candidates[i-1].a||candidates[i].b!=candidates[i-1].b)ends.push_back(i);
        ends.push_back(candidates.size());
        #pragma omp parallel for schedule(dynamic)
        for(int h=0;h<int(ends.size())-1;++h){
            int a=candidates[ends[h]].a,b=candidates[ends[h]].b,limit=min(a+b+1,2*n-1-a-b);
            Row s(d,a*step+step/2,b*step+step/2,limit*step);
            vector<Box> pending;
            for(int t=ends[h];t<ends[h+1];++t){
                int c=candidates[t].c;
                bool edge=c==limit;
                s.move(c*step+(edge?0:step/2),max(1,min(A/1024,step/32)));
                if(pass(s,middle[a],middle[b],edge?endpoint[c]:middle[c])) continue;
                for(int i:{a*2,a*2+1})for(int j:{b*2,b*2+1})for(int k:{c*2,c*2+1})
                    if(i<=j&&j<=k&&k<=i+j+1&&i+j+k<4*n) pending.push_back({i,j,k});
            }
            if(!pending.empty()){
                #pragma omp critical
                next.insert(next.end(),pending.begin(),pending.end());
            }
        }
        cout<<"stage "<<n<<" boxes "<<candidates.size()<<" children "<<next.size()<<endl;
        if(next.empty()){
            for(int f=0;f<nrows;++f)cout<<"OK "<<f+1<<" upper "<<maxima[f]<<" target "<<3*P*goal[f]<<endl;
            cout<<"PASS "<<nrows<<" rows denominator "<<3*P<<" boxes "<<total<<endl;
            return true;
        }
        candidates.swap(next);
    }
    auto t=candidates[candidates.size()/2];
    cout<<"FAILED "<<candidates.size()<<" example "<<t.a<<" "<<t.b<<" "<<t.c<<endl;
    return false;
}
int main() {
    cin>>mode>>e;
    assert(cin && (mode==0 || mode==1) && e>=0 && e<3 && (mode || e==0));
    ifstream f("../price/inputs.bin",ios::binary);
    auto read=[&](auto &v){f.read(reinterpret_cast<char*>(&v),sizeof(v));assert(f);};
    read(sine); read(cdf); load();init();
    static Data d;
    read(d);
    assert(f.peek()==EOF && cdf[8*L]==P);
    return !verify(d);
}




