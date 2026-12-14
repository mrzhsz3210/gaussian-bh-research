// Continuous two-truth, one-threshold Gaussian inequality.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using I=int64_t;
constexpr int A=16384,L=65536,F=16;
constexpr I P=1LL<<30,Q=1LL<<27,E=2048;
struct Interval {I lo,hi;};
struct Data {
    I z[6],C[21][A+1],w[21][A][2];
    I pair(int p, int t) const {
        int i=p/6, j=p%6;
        if (i>j) swap(i,j);
        return C[6*i-i*(i+1)/2+j][t];
    }
};
static_assert(sizeof(Data)==8*(6+21*(3*A+1)));
I sine[A+1],cdf[8*L+1];
I cosine(int t) {return t>A/2?-sine[t-A/2]:sine[A/2-t];}
struct Box {int a,b,c;};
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
constexpr I E2=65536;
struct Gate {
    I z,C[6][A+1],w[6][A][2];
};
static_assert(sizeof(Gate)==8*(1+6*(3*A+1)));
Data data0;
Gate gate;
int cutoff,number;
struct Score {
    I S[7][7],D[6][6],anch[6],up[6],down[6];
    I transfer[33],K,target;
    int low,high;
    I tval(int t) const {
        int unit=A/32,i=min(t/unit,31);
        return transfer[i]*P+(transfer[i+1]-transfer[i])*(t-i*unit)*(P/unit);
    }
    void load(ifstream &in) {
        in>>low>>high;
        assert(0<=low&&low<high&&high<=120000);
        for(int i=0;i<7;i++)for(int j=i;j<7;j++){
            in>>S[i][j];assert(abs(S[i][j])<=150000);
            S[j][i]=S[i][j];
        }
        for(I &v:transfer){in>>v;assert(abs(v)<=150000);}
        in>>K>>target;assert(in&&K>=0&&K<=150000&&abs(target)<=500000);
        for(int i=0;i<6;i++){
            anch[i]=S[i][6]-S[i+1][6];
            up[i]=down[i]=0;
            for(int j=0;j<7;j++){
                up[i]=max(up[i],S[i][j]-S[i+1][j]);
                down[i]=max(down[i],S[i+1][j]-S[i][j]);
                if(j<6)D[i][j]=S[i][j]+S[i+1][j+1]-S[i+1][j]-S[i][j+1];
            }
        }
    }
} scores[F];
struct Node {
    I left,right,prev,next;
    I extra=0;
    int pos,key;
} node;
const Score *current;
Interval operator+(Interval a, Interval b){return {a.lo+b.lo,a.hi+b.hi};}
Interval operator-(Interval a, Interval b){return {a.lo-b.hi,a.hi-b.lo};}
Interval operator*(Interval a, Interval b) {
    I l=a.lo*b.lo,r=a.hi*b.hi,v=a.lo*b.hi,w=a.hi*b.lo;
    return {min({l,r,v,w})/Q-1,max({l,r,v,w})/Q+1};
}
Interval operator*(I c,Interval b) {
    return c>=0?Interval{c*b.lo,c*b.hi}:Interval{c*b.hi,c*b.lo};
}
Interval sq(Interval a) {
    I u=a.lo*a.lo,v=a.hi*a.hi;
    return {a.lo<=0&&a.hi>=0?0:min(u,v)/Q-1,max(u,v)/Q+1};
}
Interval point(I n){return {n-1,n+1};}
Interval pos(Interval n){return {max(I(0),n.lo),max(I(0),n.hi)};}
constexpr Interval one={Q,Q},pi={421657428,421657429};
Interval power(Interval a) {return sq(pos(a));}
Interval bump(Interval x,Interval y,Interval z){
    auto a=power(x),b=power(y);
    auto g=sq(a)*(one-a)+sq(b)*(one-b);
    return Interval{g.lo/2-1,g.hi/2+1}+4*(a*b*(z-x*y));
}
struct Edge {
    Interval cosine_range,negative_slope;
    int start,last,mid;
    I w[36][2];
    I penalty=0;
    Edge(int k,int step,bool truth) {
        start=k*step;last=start+step;mid=start+step/2;
        cosine_range={cosine(last)-1,cosine(start)+1};
        I s=min(sine[start],sine[last]),t=max(sine[start],sine[last]);
        negative_slope=pi*Interval{s-1,t+1};
        if(!truth)penalty=interpol();
        for(int p=0;p<(truth?36:6);p++){
            int i=min(p/6,p%6),j=max(p/6,p%6),idx=6*i-i*(i+1)/2+j;
            auto &weights=truth?data0.w[idx]:gate.w[p];
            w[p][0]=120*65536;w[p][1]=0;
            for(int u=start;u<last;u++){
                w[p][0]=min(w[p][0],weights[u][0]);
                w[p][1]=max(w[p][1],weights[u][1]);
            }
        }
    }
    I interpol() const {
        auto &q=*current;
        I lo=min(sine[start],sine[last]);
        I hi=max(sine[start],sine[last]);
        Normal norm;
        norm.small=max(I(0),lo-1);norm.large=hi+1;
        bool positive=last<=A/2;
        auto cdf=[&](int i,I y,int prob){
            if(prob==0)return positive?Interval{P,P}:Interval{0,0};
            if(prob==120000)return positive?Interval{0,0}:Interval{P,P};
            auto v=point(data0.z[i])-cosine_range*point(y);
            return Interval{norm.lower(v.lo),P-norm.lower(-v.hi)};
        };
        I left=0,right=0;
        for(int i=0;i<6;i++){
            I l=node.pos-max(I(q.low),node.left),r=min(I(q.high),node.right)-node.pos;
            assert(l>=0&&r>=0);
            auto m=cdf(i,gate.z,node.pos);
            if(l>0){
                auto a=cdf(i,node.prev,node.left);
                I change=positive?a.hi-m.lo:m.hi-a.lo;
                left+=max(I(0),change)*(positive?q.up[i]:q.down[i]);
            }
            if(r>0){
                auto b=cdf(i,node.next,node.right);
                I change=positive?m.hi-b.lo:b.hi-m.lo;
                right+=max(I(0),change)*(positive?q.up[i]:q.down[i]);
            }
        }
        I l=node.pos-max(I(q.low),node.left),r=min(I(q.high),node.right)-node.pos;
        return max((left/4000+1)*l,(right/4000+1)*r);
    }
    I debit(I low,I high,int center)const{
        I a=center-start,b=last-center;
        return max(a&&high>0?(high-1)/(A/a)+1:0,b&&low<0?(-low-1)/(A/b)+1:0);
    }
};
struct Conditional {
    Normal norm;
    Interval u,v,f;
    Conditional(Interval a,Interval b,Interval c) {
        // Conditional distribution of the third variable given the first two.
        f=pos(one-sq(a));
        u=c-a*b;v=b-a*c;
        auto delta=pos(f*pos(one-sq(b))-sq(u));
        norm.small=root(f.lo*delta.lo);norm.large=root(f.hi*delta.hi)+1;
    }
    static constexpr I S=P/65536;
    Interval prob(Interval mean,I z)const {
        auto r=f*point(z)-mean;
        return {norm.lower(r.lo)/(P/S),S-norm.lower(-r.hi)/(P/S)};
    }
};
I gate_variation(const Edge& e,const Edge& other,const Edge& t){
    auto &q=*current;
    auto x=e.cosine_range,y=other.cosine_range,z=t.cosine_range;
    auto x2=power(x),y2=power(y);
    auto slope=e.negative_slope*(2*(x2*pos(x))-3*(sq(x2)*pos(x))+8*(pos(x)*y2*z)-12*(x2*y2*pos(y)));
    I low=slope.lo*q.K*(P/Q),high=slope.hi*q.K*(P/Q);
    Conditional cond(x,y,z);
    constexpr I S=Conditional::S;
    Interval zrest[6];
    for(int j=0;j<6;j++)zrest[j]=cond.f*point(data0.z[j]);
    auto second=cond.v*point(gate.z);
    for(int i=0;i<6;i++)if(q.up[i]||q.down[i]){
        auto mean=cond.u*point(data0.z[i])+second;
        I a=S*q.anch[i],b=a;
        for(int j=0;j<6;j++) if(q.D[i][j]){
            auto r=zrest[j]-mean;
            I l=cond.norm.lower(r.lo)/(P/S),h=S-cond.norm.lower(-r.hi)/(P/S);
            I u=q.D[i][j];
            a+=u*(u>=0?l:h);b+=u*(u>=0?h:l);
        }
        a=max(a,-S*q.down[i]);b=min(b,S*q.up[i]);
        low+=a*e.w[i][a<0];high+=b*e.w[i][b>0];
    }
    return e.debit(low,high,e.mid);
}
I truth_variation(const Edge& e,const Edge& x,const Edge& y,int center){
    auto &q=*current;
    int i=e.start/(A/32);
    auto rate=4*(e.negative_slope*power(x.cosine_range)*power(y.cosine_range));
    I transfer=32*(q.transfer[i]-q.transfer[i+1])*P;
    I low=rate.lo*q.K*(P/Q)+transfer,high=rate.hi*q.K*(P/Q)+transfer;
    Conditional cond(e.cosine_range,y.cosine_range,x.cosine_range);
    Interval xi[6],yj[6];
    constexpr I S=Conditional::S;
    for(int j=0;j<6;j++){
        xi[j]=cond.u*point(data0.z[j]);
        yj[j]=cond.v*point(data0.z[j]);
    }
    auto rest=cond.f*point(gate.z);
    for(int i=0;i<6;i++)for(int j=0;j<6;j++)if(q.D[i][j]){
        auto r=rest-xi[i]-yj[j];
        I l=cond.norm.lower(r.lo)/(P/S),h=S-cond.norm.lower(-r.hi)/(P/S);
        I u=q.D[i][j];int k=i*6+j;
        low+=u*(u>=0?l*e.w[k][0]:h*e.w[k][1]);
        high+=u*(u>=0?h*e.w[k][1]:l*e.w[k][0]);
    }
    return e.debit(low,high,center);
}
struct Sweep {
    I u,v,base,top,score;
    int pos;
    const Score &q;
    Sweep(int x,int y,int end):u(cosine(x)),v(cosine(y)),base(cosine(end)),top(cosine(y-x)),pos(end),q(*current) {
        auto z=data0.z;
        I level=(I(node.pos)*P)/1000;
        score=q.S[6][6]*level+abs(q.S[6][6]);
        for(int i=0;i<6;i++) {
            score+=q.anch[i]*(gate.C[i][x]+gate.C[i][y])+2*E2*abs(q.anch[i]);
            for(int j=0;j<6;j++) if(q.D[i][j]){
                I a=gate.C[i][x]+gate.C[j][y]-level,b=data0.pair(6*i+j,end);
                I h=sine[y]*z[i]+sine[x]*z[j];
                I sign=sine[end]*gate.z+(x+y>A?h:-h);
                if(x+y>A){b+=a+120*P-P*(i+j+2);a=0;}
                I coeff=q.D[i][j];
                I start=sign>32*Q?b:sign< -32*Q?a:(coeff>0?max(a,b):min(a,b));
                score+=coeff*start+(2*E2+2*E+10)*abs(coeff);
            }
        }
    }
    void move(int to,int stride) {
        const I *z=data0.z;
        while(pos>to) {
            int prev=pos;pos-=stride;
            I a=cosine(prev),b=cosine(pos),m=(a+b)/2,w=(b-a)/2;
            Normal phi(a,b,base,top);
            for(int i=0;i<6;i++)for(int j=0;j<6;j++)if(q.D[i][j]){
                I mass=data0.pair(i*6+j,pos)-data0.pair(i*6+j,prev);
                if(!mass)continue;
                I lambda=v*z[i]+u*z[j];
                I eta=(u-v*m/Q)*z[i]+(v-u*m/Q)*z[j];
                I mid=((Q-m*m/Q)*gate.z-eta)/Q;
                I rad=w*((abs(lambda-2*m*gate.z)+w*abs(gate.z))/Q)/Q+512;
                I coeff=q.D[i][j];
                I added=coeff>0?(mass*(P-phi.lower(-mid-rad))+P-1)/P:mass*phi.lower(mid-rad)/P;
                score+=coeff*added;
            }
        }
        assert(pos==to);
    }
};
I peak;
bool pass(const Sweep& row,const Edge& x,const Edge& y,const Edge& t){
    const Score &q=*current;
    I center=row.score+q.tval(row.pos)+q.K*(P/Q)*bump(point(row.u),point(row.v),point(cosine(row.pos))).hi;
    I score=center+node.extra+x.penalty+y.penalty+gate_variation(x,y,t)+gate_variation(y,x,t)+truth_variation(t,x,y,row.pos);
    if(score>=P*q.target)return false;
    #pragma omp critical
    peak=max(peak,score);
    return true;
}
bool verify(){
    vector<Box> cells;
    peak=INT64_MIN;
    for(int i=0;i<32;i++)for(int j=i;j<32;j++)for(int k=cutoff;k<32;k++)
        if(k+1>=j-i && k<=i+j+1 && i+j+k<=63)cells.push_back({i,j,k});
    I total=0;
    for(int n=32;n<=2048;n*=2) {
        total+=cells.size();
        int step=A/n;
        vector<Edge> x,t;
        for(int i=0;i<n;i++){
            x.emplace_back(i,step,false);t.emplace_back(i,step,true);
        }
        vector<Box> next;
        sort(cells.begin(),cells.end(),[](Box a,Box b){
            if(a.a!=b.a)return a.a<b.a;
            if(a.b!=b.b)return a.b<b.b;
            return a.c>b.c;
        });
        vector<int> ends{0};
        for(int i=1;i<int(cells.size());i++)
            if(cells[i].a!=cells[i-1].a || cells[i].b!=cells[i-1].b)ends.push_back(i);
        ends.push_back(cells.size());
        #pragma omp parallel for schedule(dynamic)
        for(int h=0;h<int(ends.size())-1;h++){
            int a=cells[ends[h]].a,b=cells[ends[h]].b,limit=min(a+b+1,2*n-a-b-1);
            Sweep row(x[a].mid,x[b].mid,limit*step);
            vector<Box> pending;
            for(int p=ends[h];p<ends[h+1];p++){
                int c=cells[p].c;
                int center=clamp(t[c].mid,(b-a)*step,limit*step);
                assert(t[c].start<=center && center<=t[c].last);
                row.move(center,max(1,min(A/512,step/16)));
                if(pass(row,x[a],x[b],t[c]))continue;
                for(int i:{2*a,2*a+1})for(int j:{2*b,2*b+1})for(int k:{2*c,2*c+1})
                    if(i<=j&&k+1>=j-i&&k<=i+j+1&&i+j+k<4*n)pending.push_back({i,j,k});
            }
            if(!pending.empty()){
                #pragma omp critical
                next.insert(next.end(),pending.begin(),pending.end());
            }
        }
        if(next.empty()){
            cout<<"PASS "<<node.key<<" "<<node.pos<<" "<<node.left<<" "<<node.right<<" depth "<<n<<" boxes "<<total<<" top "<<peak<<" target "<<P*current->target<<endl;
            return true;
        }
        if(next.size()>300000 || n==2048){
            auto b=next[next.size()/2];
            cout<<"FAIL "<<node.key<<" "<<node.pos<<" "<<node.left<<" "<<node.right<<" depth "<<n<<" pending "<<next.size()<<" sample "<<b.a<<" "<<b.b<<" "<<b.c<<endl;
            return false;
        }
        cells.swap(next);
    }
    return false;
}
int main(){
    ifstream f("inputs.bin",ios::binary);
    auto read=[&](auto &v){f.read(reinterpret_cast<char*>(&v),sizeof(v));assert(f);};
    read(sine);read(cdf);read(data0);
    assert(f.peek()==EOF);
    ifstream prices("gate.txt");
    prices>>number>>cutoff;
    assert(prices&&1<=number&&number<=F&&0<=cutoff&&cutoff<32);
    for(int i=0;i<number;i++)scores[i].load(prices);
    prices>>ws;assert(prices.eof());
    int failed=0;
    while(cin>>node.key>>node.pos>>node.left>>node.prev>>node.right>>node.next){
        assert(1<=node.key&&node.key<=number);
        current=&scores[node.key-1];
        assert(current->low<=node.left&&node.left<=node.pos&&node.pos<=node.right&&node.right<=current->high);
        ifstream file("g"+to_string(node.pos)+".bin",ios::binary);
        file.read(reinterpret_cast<char*>(&gate),sizeof(gate));assert(file&&file.peek()==EOF);
        node.extra=0;
        if(node.pos==10 || node.pos==119990){
            I amount=0;
            for(auto &row:current->S)for(I v:row)amount=max(amount,abs(v));
            node.extra=(amount*P+99)/100;
        }
        failed+=!verify();
    }
    return failed>0;
}
