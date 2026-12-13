// Integer verifier of the middle interval. See audit.md for scale conventions.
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
constexpr I P=1LL<<30,Q=1LL<<27,E=P/8192;
struct Interval {I lo,hi;};
struct Data {
    I id,goal,invr,z[4],g[2][A/2+1],C[10][A+1];
    I pair(int p, int t) const {
        int i=p/4, j=p%4;
        if (i>j) swap(i,j);
        return C[4*i-i*(i+1)/2+j][t];
    }
    I cost(int m,int t) const { return g[m][min(t,A/2)]; }
};
static_assert(sizeof(Data)==8*(7+2*(1+A/2)+10*(A+1)));
I sine[A+1],cdf[8*L+1];
I cosine(int t) {return t>A/2?-sine[t-A/2]:sine[A/2-t];}
struct Box {int a,b,c;};
struct Coef {int pos,coeff;};
vector<Coef> sums[F];
int changes[3][F][16][2];
bool active[4][4][4];
int score(int which,int i,int j,int k) {
    if(max({i,j,k})>5) return 0;
    int u[]={i,j,k};
    if(which==0) {
        // Test actual BH crossings by counting at each rank.
        for(int h=3;h>=1;--h) if((i<=h)+(j<=h)+(k<=h)>=h) return 12;
        for(int h=3;h>=1;--h) if((i<=h+1)+(j<=h+1)+(k<=h+1)>=h) return 12*h/(h+1);
        return 0;
    }
    if(which==7) return (k==5)*(-6*(i<=2 && j<=2)-12*(i==3 && (j==2 || j==3)));
    int h=(which-1)%3, l=u[(h+1)%3], m=u[(h+2)%3];
    return -12*(u[h]==1+(which>=4) && l>=4 && m>=4 && (l==5 || m==5));
}
void init() {
    for(int f=0; f<F; ++f) {
        for(int i=1;i<=5;++i)for(int j=1;j<=5;++j)for(int k=1;k<=5;++k) {
            int v=0;
            for(int a:{0,1})for(int b:{0,1})for(int c:{0,1})
                v+=(1-2*((a+b+c)%2))*score(f,i+a,j+b,k+c);
            if(v) {
                int pos=25*(i-1)+5*(j-1)+k-1;
                assert(pos!=124);
                sums[f].push_back({pos,v});
                if(max({i,j,k})<=4) active[i-1][j-1][k-1]=true;
            }
        }
        for(int e=0;e<3;++e)for(int p=0;p<16;++p)for(int h=1;h<=5;++h) {
            auto value=[&](int a,int b) {
                int v[3];
                v[e]=1+p/4+a; v[(e+1)%3]=1+p%4+b; v[(e+2)%3]=h;
                return score(f,v[0],v[1],v[2]);
            };
            int v=value(0,0)+value(1,1)-value(0,1)-value(1,0);
            auto &r=changes[e][f][p];
            r[0]=max(r[0],v); r[1]=max(r[1],-v);
        }
    }
}
struct Edge {
    I side[3][F],pos=0,neg=0;
    Edge(const Data &d,int start,int step,bool endpoint) {
        int mid=start+(endpoint?0:step/2),end=start+step;
        for(int p:{2,3}) {
            if(start<A/2) pos+=2*d.pair(p,start)-d.pair(p+4,end)+3*E;
            else neg+=d.pair(p+4,start)-2*d.pair(p,end)+3*E;
        }
        for(int e=0;e<3;++e)for(int f=0;f<F;++f) {
            I dn=0,up=0;
            for(int p=0;p<16;++p) {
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
struct Row {
    const Data &d;
    int pos;
    I u,v,base,top;
    Interval T[125]{};
    Row(const Data &data,int x,int y,int end):d(data),pos(end),u(cosine(x)),
        v(cosine(y)),base(cosine(end)),top(cosine(y-x)) {
        const I *z=d.z;
        for(int i=0;i<=4;++i)for(int j=0;j<=4;++j)for(int k=0;k<=4;++k) {
            auto &r=T[25*i+5*j+k];
            if((i==4)+(j==4)+(k==4)>=2) {
                I w=P*(1+min({i,j,k}));
                r={w,w}; // all-fifth coefficient is zero
            } else if(i==4||k==4) {
                I w=i==4?d.pair(j*4+k,y):d.pair(i*4+j,x);
                r={w-E,w+E};
            } else if(j!=4 && active[i][j][k]) {
                I b=d.pair(4*i+k,end);
                I a=d.pair(4*i+j,x)+d.pair(4*j+k,y)-P*(j+1);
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
            for(int i=0;i<4;++i)for(int k=0;k<4;++k) {
                I mass=d.pair(i*4+k,pos)-d.pair(i*4+k,prev);
                assert(0<=mass && mass<=5*P);
                if(!mass) continue;
                I lambda=v*z[i]+u*z[k];
                I eta=(u-v*m/Q)*z[i]+(v-u*m/Q)*z[k];
                for(int j=0;j<4;++j) if(active[i][j][k]) {
                    I mid=((Q-m*m/Q)*z[j]-eta)/Q;
                    I rad=w*((abs(lambda-2*m*z[j])+w*abs(z[j]))/Q)/Q+256;
                    I p=phi.lower(mid-rad),q=P-phi.lower(-mid-rad);
                    auto &r=T[25*i+5*j+k];
                    r.lo+=mass*p/P;
                    r.hi+=(mass*q+P-1)/P;
                }
            }
        }
        assert(pos==to);
        for(int i=0;i<4;++i)for(int k=0;k<4;++k) {
            I x=d.pair(i*4+k,to); T[25*i+20+k]={x-E,x+E};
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
    bool angles(int i,int l,int r) const {
        int j=(i+1)%3,k=(i+2)%3,t[3];
        t[i]=l;t[j]=max(l,theta[i]-r);t[k]=max(l,theta[k]-r);
        I loss=4*max(I(0),two-12*d.cost(1,t[0]));
        for(int b=0;b<3;++b) loss+=3*max(I(0),one[b]-12*d.cost(0,t[b]));
        if(loss>=need) return true;
        return r-l>2 && angles(i,l,(l+r)/2) && angles(i,(l+r)/2,r);
    }
    bool pass(const Row &s,const Edge &a,const Edge &b,const Edge &c) {
        const Edge *e[]={&a,&b,&c};
        auto up=[&](int f) {
            return s.score_upper(f)+a.side[0][f]+b.side[1][f]+c.side[2][f];
        };
        need=6*(up(0)-12*d.goal);
        if(need<=0)return true;
        for(int i=0;i<3;++i) {
            int k=(i+2)%3;
            one[i]=max(-up(1+i)-12*(e[i]->neg+e[k]->neg),
                       -up(4+i)-12*(e[i]->pos+e[k]->pos));
        }
        two=-up(7)-12*P;
        return angles(0,0,A/2)&&angles(1,0,A/2)&&angles(2,0,A/2);
    }
};
bool verify(const Data &d) {
    vector<Box> candidates;
    for(int a=0;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)
        if(c<=a+b+1 && a+b+c<=63)candidates.push_back({a,b,c});
    I total=0;
    for(int n=32;n<=1024;n*=2) {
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
                s.move(c*step+(edge?0:step/2),min(A/1024,step/4));
                Compare t{d,{a*step,b*step,c*step},{},0,0};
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
    ifstream f("arb_inputs.bin",ios::binary);
    auto read=[&](auto &v){f.read(reinterpret_cast<char*>(&v),sizeof(v));assert(f);};
    read(sine); read(cdf); init();
    vector<Data> input(121);
    for(int j=0;j<121;++j) {read(input[j]);assert(input[j].id==j+1);}
    assert(f.peek()==EOF && cdf[8*L]==P);
    int bad=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:bad)
    for(int j=0;j<121;++j)bad+=!verify(input[j]);
    return bad;
}
