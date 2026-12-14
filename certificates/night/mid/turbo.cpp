// Trivariate Gaussian certificate. Thresholds are read from level.bin.
// The tagged pair is (0,2); the middle coordinate has 1..5 cut points.
// Geometry and signed derivatives follow advance/price/verify.cpp.
#ifdef NDEBUG
#error Assertions are required for this verifier.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using I=int64_t;
constexpr int A=8192,L=65536,F=48;
constexpr I P=1LL<<31,Q=1LL<<27;
struct Interval { I lo,hi; };
struct Pair {
    I err,c[A+1];
    int w[A][2];
};
static_assert(sizeof(Pair)==8*(A+2+A));
I sine[A+1],cdf[8*L+1];
I cosine(int t){return t>A/2?-sine[t-A/2]:sine[A/2-t];}
struct Box { int a,b,c; uint64_t mask; };
struct Coef { int pos,coeff; };
int k0,k1,x0,y0,nrows,d,N,uniform;
I p[40],z[40],u[40],goal[F],maxima[F];
vector<Pair> pairs;
int nodes[3][5],len[3];
const Pair *edge[3][25];
int price[F][6][6][6],split[3][F][25][6];
int changes[3][F][25][2];
bool active[5][5][5];
vector<Coef> sums[F];

void load(ifstream &f){
    auto read=[&](void*ptr,size_t n){f.read(static_cast<char*>(ptr),n);assert(f);};
    I size; read(&size,8); assert(5<=size&&size<=40); N=size;
    read(u,N*8); read(p,N*8); read(z,N*8);
    pairs.resize(5*N-10);
    read(pairs.data(),sizeof(Pair)*pairs.size());
    assert(f.peek()==EOF);
    for(int i=0;i<N;++i)assert(abs(z[i])<=3*Q && 0<p[i]&&p[i]<P);
}

void init(){
    cin>>k0>>k1>>x0>>y0>>d>>nrows;uniform=(k0==x0&&k0==y0&&k0>0&&k1==32);
    assert(cin&&k0>=0&&k0<k1&&k1<=32&&x0>=0&&x0<=y0&&y0<32);
    assert(1<=nrows&&nrows<=F&&1<=d&&d<=5);
    len[0]=len[2]=5; len[1]=d;
    for(int i=0;i<5;++i)nodes[0][i]=nodes[2][i]=i;
    for(int i=0;i<d;++i){
        I a;cin>>a;
        int j=find(u,u+N,a)-u;
        assert(cin&&j<N&&(!i||a>u[nodes[1][i-1]]));
        nodes[1][i]=j;
    }
    for(int e=0;e<3;++e)for(int i=0;i<len[e];++i)for(int j=0;j<len[(e+1)%3];++j){
        int x=nodes[e][i],y=nodes[(e+1)%3][j];
        if(x>y)swap(x,y);
        assert(x<5);
        edge[e][5*i+j]=&pairs[N*x-x*(x+1)/2+y];
    }
    for(int f=0;f<nrows;++f){
        for(int i=0;i<6;++i)for(int k=i;k<6;++k)for(int j=0;j<=d;++j){
            int &v=price[f][i][j][k];
            cin>>v; assert(cin&&abs(v)<=300000); price[f][k][j][i]=v;
        }
        cin>>goal[f];assert(cin&&abs(goal[f])<=1000000*P);
        auto value=[&](int i,int j,int k){
            return i>5||j>d||k>5 ? 0:price[f][i][j][k];
        };
        I norm=0;
        for(int i=0;i<6;++i)for(int j=0;j<=d;++j)for(int k=0;k<6;++k){
            int v=0;
            for(int a:{0,1})for(int b:{0,1})for(int c:{0,1})
                v+=(1-2*((a+b+c)%2))*value(i+a,j+b,k+c);
            if(v){
                sums[f].push_back({36*i+6*j+k,v});
                if(i<5&&j<d&&k<5)active[i][j][k]=true;
                norm+=abs(v);
            }
        }
        assert(norm<=10000000);
        if(uniform){
            assert(d==5);
            for(int i=0;i<5;++i)assert(nodes[1][i]==i);
            for(int i=0;i<6;++i)for(int j=0;j<6;++j)for(int k=0;k<6;++k)
                assert(value(i,j,k)==value(j,k,i));
        }
        for(int e=0;e<3;++e)for(int i=0;i<len[e];++i)for(int j=0;j<len[(e+1)%3];++j)
        for(int k=0;k<=len[(e+2)%3];++k){
            auto item=[&](int a,int b){
                int h[3];h[e]=i+a;h[(e+1)%3]=j+b;h[(e+2)%3]=k;
                return value(h[0],h[1],h[2]);
            };
            int w=item(0,0)+item(1,1)-item(0,1)-item(1,0);
            int t=5*i+j;
            split[e][f][t][k]=w;
            auto &r=changes[e][f][t];
            r[0]=max(r[0],w);r[1]=max(r[1],-w);
        }
    }
}

struct Edge {
    I side[F]={},lo,hi,w[25][2],distance[2];
    Edge(int e,int start,int step,int use){
        int mid=start+(use+1)*step/2,end=start+step;
        lo=cosine(end)-1;hi=cosine(start)+1;
        distance[0]=mid-start;distance[1]=end-mid;
        I dn[F]={},up[F]={};
        for(int t=0;t<25;++t)if(edge[e][t]){
            const Pair &a=*edge[e][t];
            int l=65536,h=0;
            for(int k=start;k<end;++k){
                l=min(l,a.w[k][0]); h=max(h,a.w[k][1]);
            }
            w[t][0]=l;w[t][1]=h;
            I x=use<0?0:a.c[start]-a.c[mid]+a.err;
            I y=use>0?0:a.c[mid]-a.c[end]+a.err;
            for(int f=0;f<nrows;++f){
                dn[f]+=changes[e][f][t][0]*x;
                up[f]+=changes[e][f][t][1]*y;
            }
        }
        for(int f=0;f<nrows;++f)side[f]=max(dn[f],up[f]);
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
    Tight(const Edge**e,int x,uint64_t mask){
        int y=(x+1)%3,r=(x+2)%3;
        const Edge& a=*e[x],&b=*e[y],&c=*e[r];
        I ta=(a.lo+a.hi)/2,da=(a.hi-a.lo+1)/2;
        I tb=(b.lo+b.hi)/2,db=(b.hi-b.lo+1)/2;
        I tc=(c.lo+c.hi)/2,dc=(c.hi-c.lo+1)/2;
        I u=tc-ta*tb/Q,v=tb-ta*tc/Q,t=ta-tb*tc/Q;
        I f0=Q-ta*ta/Q;
        I det=Q-(ta*ta+tb*tb+tc*tc)/Q+2*(ta*tb/Q)*tc/Q;
        I ds=da+db+dc;
        I dr=(2*(abs(t)*da+abs(v)*db+abs(u)*dc)+ds*ds)/Q+2*(da*db/Q)*dc/Q+24;
        I dl=max(I(0),det-dr),dh=max(I(1),det+dr);
        I fl=max(I(0),Q-sqhi(a.lo,a.hi)/Q-1),fh=Q-sqlo(a.lo,a.hi)/Q+1;
        Normal norm;
        norm.small=root(fl*dl);norm.large=root(fh*dh)+1;
        I residue=3*da*ds/Q+48;
        constexpr I S=P/65536;
        I side[F][2]={};
        for(int i=0;i<len[x];++i)for(int j=0;j<len[y];++j){
            int t=5*i+j;
            I zi=z[nodes[x][i]],zj=z[nodes[y][j]];
            I h=u*zi+v*zj,m=tb*zi+tc*zj;
            I rr=abs(ta*zi/Q-zj)*db+abs(ta*zj/Q-zi)*dc;
            I lo[5],hi[5];
            for(int k=0;k<len[r];++k){
                I zk=z[nodes[r][k]];
                I center=(f0*zk-h)/Q;
                I radius=(abs((m-2*ta*zk)/Q)*da+rr)/Q+residue;
                lo[k]=norm.lower(center-radius)/(P/S);
                hi[k]=S-norm.lower(-center-radius)/(P/S);
            }
            for(uint64_t bits=mask;bits;bits&=bits-1){
                int f=__builtin_ctzll(bits);
                auto ref=split[x][f][t];
                I n=S*ref[len[r]],m=n;
                for(int k=0;k<len[r];++k){
                    int w=ref[k]-ref[k+1];
                    n+=w*(w>=0?lo[k]:hi[k]);m+=w*(w>=0?hi[k]:lo[k]);
                }
                n=max(n,-S*changes[x][f][t][1]);m=min(m,S*changes[x][f][t][0]);
                side[f][0]+=m*a.w[t][m>=0];
                side[f][1]-=n*a.w[t][n<=0];
            }
        }
        for(uint64_t bits=mask;bits;bits&=bits-1){
            int f=__builtin_ctzll(bits);
            for(int j=0;j<2;++j){
                I v=side[f][j],den=a.distance[j]?A/a.distance[j]:0;
                if(v>0&&den>0)adjust[f]=max(adjust[f],(v+den-1)/den);
            }
            adjust[f]=min(adjust[f],a.side[f]);
        }
    }
};
template<int X>
struct Row {
    static constexpr int Y=(X+1)%3,Z=(X+2)%3;
    static int index(int i,int j,int k){
        if constexpr(X==0)return 36*i+6*j+k;
        if constexpr(X==1)return 36*k+6*i+j;
        return 36*j+6*k+i;
    }
    static bool use(int i,int j,int k){
        if constexpr(X==0)return active[i][j][k];
        if constexpr(X==1)return active[k][i][j];
        return active[j][k][i];
    }
    int pos;
    I a,b,base,top;
    Interval T[216]{};
    Row(int x,int y,int end):pos(end),a(cosine(x)),b(cosine(y)),base(cosine(end)),top(cosine(y-x)){
        for(int i=0;i<=len[X];++i)for(int j=0;j<=len[Y];++j)for(int k=0;k<=len[Z];++k){
            auto &r=T[index(i,j,k)];
            int count=(i<len[X])+(j<len[Y])+(k<len[Z]);
            if(count==0)r={P,P};
            else if(count==1){
                I v=p[i<len[X]?nodes[X][i]:j<len[Y]?nodes[Y][j]:nodes[Z][k]]; r={v-1,v+1};
            }else if(count==2){
                if(j<len[Y]){
                    const Pair &q=i==len[X]?*edge[Y][5*j+k]:*edge[X][5*i+j];
                    I t=q.c[i==len[X]?y:x];r={t-q.err,t+q.err};
                }
            }else if(use(i,j,k)){
                int m=nodes[Y][j];
                const Pair &q=*edge[X][5*i+j],&v=*edge[Y][5*j+k],&w=*edge[Z][5*k+i];
                I one=w.c[end];
                I two=q.c[x]+v.c[y]-p[m];
                I h=sine[y]*z[nodes[X][i]]+sine[x]*z[nodes[Z][k]];
                I sign=sine[end]*z[m]+(x+y>A?h:-h);
                if(x+y>A){one+=two+P-p[nodes[X][i]]-p[nodes[Z][k]];two=0;}
                I l=sign>24*Q?one:sign< -24*Q?two:min(one,two);
                I t=sign>24*Q?one:sign< -24*Q?two:max(one,two);
                I E=q.err+v.err+2*w.err+16;
                r={l-E,t+E};
            }
        }
    }
    void move(int to,int stride) {
        while(pos>to){
            int prev=pos;
            pos-=stride;
            I x=cosine(prev),y=cosine(pos),m=(x+y)/2,w=(y-x)/2;
            Normal phi(x,y,base,top);
            for(int i=0;i<len[X];++i)for(int k=0;k<len[Z];++k){
                const Pair &t=*edge[Z][5*k+i];
                I mass=t.c[pos]-t.c[prev];
                assert(0<=mass && mass<=P);
                if(!mass)continue;
                I lambda=b*z[nodes[X][i]]+a*z[nodes[Z][k]];
                I eta=(a-b*m/Q)*z[nodes[X][i]]+(b-a*m/Q)*z[nodes[Z][k]];
                for(int j=0;j<len[Y];++j)if(use(i,j,k)){
                    I h=z[nodes[Y][j]];
                    I mid=((Q-m*m/Q)*h-eta)/Q;
                    I rad=w*((abs(lambda-2*m*h)+w*abs(h))/Q)/Q+256;
                    I lo=phi.lower(mid-rad),hi=P-phi.lower(-mid-rad);
                    auto &r=T[index(i,j,k)];
                    r.lo+=mass*lo/P;
                    r.hi+=(mass*hi+P-1)/P;
                }
            }
        }
        assert(pos==to);
        for(int i=0;i<len[X];++i)for(int k=0;k<len[Z];++k){
            const Pair &q=*edge[Z][5*k+i];
            I x=q.c[to];T[index(i,len[Y],k)]={x-q.err,x+q.err};
        }
    }
    I score(int f) const {
        I v=0;
        for(auto t:sums[f])v+=t.coeff*(t.coeff<0?T[t.pos].lo:T[t.pos].hi);
        return v;
    }
};
struct Stats {
    I upper[F],trial[F];
    Box witness[F];
    int count[F]={};
    Stats(){
        fill_n(upper,F,INT64_MIN);
        fill_n(trial,F,INT64_MIN);
    }
    void merge(const Stats& s){
        for(int i=0;i<nrows;++i){
            upper[i]=max(upper[i],s.upper[i]);
            count[i]+=s.count[i];
            if(s.trial[i]>trial[i]){
                trial[i]=s.trial[i];witness[i]=s.witness[i];
            }
        }
    }
};
template<int X>
uint64_t pending(const Row<X>&row,const Edge &a,const Edge &b,const Edge &c,Box box,Stats& log){
    const Edge *e[3]; e[X]=&a;e[(X+1)%3]=&b;e[(X+2)%3]=&c;
    I base[F],upper[F];
    uint64_t tight=0,fail=0;
    for(uint64_t bits=box.mask;bits;bits&=bits-1){
        int f=__builtin_ctzll(bits);
        base[f]=row.score(f);
        I quick=base[f]+a.side[f]+b.side[f]+c.side[f];
        if(quick>=goal[f]){tight|=1ULL<<f;upper[f]=base[f];}
        else log.upper[f]=max(log.upper[f],quick);
    }
    if(!tight)return 0;
    for(int x=0;x<3;++x){
        Tight t(e,x,tight);
        for(uint64_t bits=tight;bits;bits&=bits-1){
            int f=__builtin_ctzll(bits);
            upper[f]+=t.adjust[f];
        }
    }
    for(uint64_t bits=tight;bits;bits&=bits-1){
        int f=__builtin_ctzll(bits);
        if(upper[f]>=goal[f]){
            fail|=1ULL<<f;
            ++log.count[f];
            if(base[f]>log.trial[f]){
                log.trial[f]=base[f];log.witness[f]=box;
            }
        }else log.upper[f]=max(log.upper[f],upper[f]);
    }
    return fail;
}

template<int X>
bool verify(){
    vector<Box> boxes;
    fill_n(maxima,F,INT64_MIN);
    for(int a=0;a<32;++a)for(int b=a;b<32;++b)
        for(int c=b;c<min({a+b+2,32,64-a-b});++c){
            int h[3]={a,b,c};
            int mark=h[2-X];
            if(mark<k0||mark>=k1)continue;
            int lo=X==2?b:a,hi=X==0?b:c;
            if(lo<x0||hi<y0)continue;
            boxes.push_back({a,b,c,(1ULL<<nrows)-1});
        }
    cout<<"rotation "<<X<<endl;
    if(boxes.empty()){cout<<"EMPTY"<<endl;return true;}
    I total=0;
    for(int n=32;n<=4096;n*=2){
        total+=boxes.size();
        int step=A/n;
        vector<Edge> ex,ey,ec[3];
        for(int i=0;i<n;++i){
            ex.emplace_back(X,i*step,step,0);ey.emplace_back((X+1)%3,i*step,step,0);
            for(int t=-1;t<=1;++t)ec[t+1].emplace_back((X+2)%3,i*step,step,t);
        }
        vector<Box> next;
        sort(boxes.begin(),boxes.end(),[](Box a,Box b){
            if(a.a!=b.a)return a.a<b.a;
            if(a.b!=b.b)return a.b<b.b;
            return a.c>b.c;
        });
        vector<int> ends{0};
        for(int i=1;i<int(boxes.size());++i)
            if(boxes[i].a!=boxes[i-1].a||boxes[i].b!=boxes[i-1].b)ends.push_back(i);
        ends.push_back(boxes.size());
        Stats log;
        #pragma omp parallel for schedule(dynamic)
        for(int h=0;h<int(ends.size())-1;++h){
            int a=boxes[ends[h]].a,b=boxes[ends[h]].b,limit=min(a+b+1,2*n-a-b-1);
            Row<X> s(a*step+step/2,b*step+step/2,limit*step);
            vector<Box> children;
            Stats current;
            for(int t=ends[h];t<ends[h+1];++t){
                int c=boxes[t].c;
                int use=c==limit?-1:c==b-a-1?1:0;
                s.move(c*step+(use+1)*step/2,max(1,min(A/512,step/4)));
                uint64_t mask=pending(s,ex[a],ey[b],ec[use+1][c],boxes[t],current);
                if(!mask)continue;
                for(int i:{a*2,a*2+1})for(int j:{b*2,b*2+1})for(int k:{c*2,c*2+1})
                    if(i<=j&&j<=k&&k<=i+j+1&&i+j+k<4*n&&k>=j-i-1)children.push_back({i,j,k,mask});
            }
            #pragma omp critical
            {
                next.insert(next.end(),children.begin(),children.end());log.merge(current);
            }
        }
        for(int f=0;f<nrows;++f)maxima[f]=max(maxima[f],log.upper[f]);
        cout<<"n "<<n<<" boxes "<<boxes.size()<<" children "<<next.size()<<endl;
        if(next.empty()){
            for(int f=0;f<nrows;++f)cout<<"OK "<<f<<" upper "<<maxima[f]<<" target "<<goal[f]<<endl;
            cout<<"PASS "<<nrows<<" rows boxes "<<total<<endl;
            return true;
        }
        if(n>=512)for(int f=0;f<nrows;++f)if(log.count[f]){
            auto t=log.witness[f];
            cout<<"pending "<<f<<" count "<<log.count[f]<<" at "<<t.a<<" "<<t.b<<" "<<t.c<<" deficit "<<log.trial[f]-goal[f]<<endl;
        }
        if(next.size()>1500000)break;
        boxes.swap(next);
    }
    cout<<"FAILED"<<endl;return false;
}
int main(){
    ifstream f("common.bin",ios::binary);
    f.read(reinterpret_cast<char*>(sine),sizeof(sine));
    f.read(reinterpret_cast<char*>(cdf),sizeof(cdf));
    assert(f&&f.peek()==EOF&&cdf[8*L]==P);
    ifstream input("level.bin",ios::binary);
    load(input);
    init();
    return !(verify<0>()&&(uniform||(verify<1>()&&verify<2>())));
}


