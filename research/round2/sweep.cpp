// C++17, binary64, round to nearest. See mid/verification.md for enclosures.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>
#include <omp.h>
using namespace std;
constexpr int A=65536, N=262144, L=4096, NF=8;
constexpr double err=6e-5, pad=1e-12;
double sn[A+1], om[N], xp[41*L+1], normal[8*L+1];
double r,l,z[4],w[2],zl[2],goal, G[2][A+1], C[A+1][16];
template<size_t n> void load(ifstream& f,double (&a)[n]){
    f.read((char*)a,sizeof(a)); assert(f);
}
double interp(double x,const double *y){
    int i=int(x);return y[i]+(y[i+1]-y[i])*(x-i);
}
double cdf(double x){
    if(x>=8)return 1;
    if(x<=-8)return 0;
    return x>=0?interp(x*L,normal):1-interp(-x*L,normal);
}
double sq(double x){return x*x;}
double cs(int i){return sn[abs(A/2-i)]*(i>A/2?-1:1);}
double weight(int t,double u,double v){
    double a=0.25*(sq(u+v)/om[N-1-t]+sq(u-v)/om[t]);
    return a>=41?0:interp(a*L,xp);
}
void prepare(){
    // Global null: left endpoint, start from independence.
    double s=0,best=0;
    for(int i=N/2;i<N;i++){
        s+=(2*weight(i,zl[0],zl[1])-weight(i,zl[1],zl[1]))/(2*N);
        best=max(s,best);
    }
    goal=(4*l+max(0.,best-1e-5))/r-1e-7;
    for(int m=0;m<2;m++){
        G[m][0]=1;
        for(int t=1;t<=A;t++)
            G[m][t]=t>=A/2?0:min(1.,2*cdf(w[m]*cs(t)/(2*sn[t]))-1+1e-7);
    }
    #pragma omp parallel for
    for(int p=0;p<16;p++){
        int i=p/4,j=p%4;
        double q=min(i,j)+1;
        C[0][p]=q;
        for(int t=0;t<N;t++){
            q-=weight(t,z[i],z[j])/(2*r*N);
            if((t+1)%(N/A)==0)C[(t+1)/(N/A)][p]=q;
        }
    }
}
// All payoffs in twelfths. H,-D_i,-E_i,-(D12/2+E12).
int payoff(int f,int i,int j,int k){
    int a[3]={i,j,k};
    if(f==0){
        sort(a,a+3);int s=0;
        for(int d=0;d<3;d++){
            if(a[d]<=d+1)return 12;
            if(a[d]<=d+2)s=d+1;
        }
        return 12*s/(s+1);
    }
    if(f==7){
        if(k!=5)return 0;
        if(i<=2&&j<=2)return -6;
        return (i==3&&j>=2&&j<=3)?-12:0;
    }
    int u=(f-1)%3,v=a[(u+1)%3],t=a[(u+2)%3];
    return a[u]==1+(f>3)&&min(v,t)>3&&max(v,t)>4?-12:0;
}
struct Term {int id,coef;};
vector<Term> terms[NF];
int deriv[3][NF][16][2];
void differences(){
    for(int f=0;f<NF;f++){
        int v[125];
        for(int i=0;i<125;i++)v[i]=payoff(f,i/25+1,i/5%5+1,i%5+1);
        for(int e=0;e<3;e++){
            int u=25/(e==0?1:e==1?5:25),t=e==0?5:e==1?1:25,k=31-u-t;
            for(int p=0;p<16;p++)for(int h=0;h<5;h++){
                int d=(p/4)*u+(p%4)*t+h*k;
                int m=v[d]-v[d+u]-v[d+t]+v[d+u+t];
                auto &a=deriv[e][f][p];a[0]=max(a[0],m);a[1]=max(a[1],-m);
            }
        }
        for(int d:{1,5,25})for(int i=0;i<125;i++)if(i/d%5<4)v[i]-=v[i+d];
        assert(v[124]==0);
        for(int i=0;i<125;i++)if(v[i])terms[f].push_back({i,v[i]});
    }
}
struct Bound{double lo,hi;};
struct Edge{double extra[3][NF],neg,pos;};
Edge edge[2][4096]; // regular half-step centre or left endpoint for c
void edges(int n){
    int step=A/n;
    for(int j=0;j<n;j++)for(int h=0;h<2;h++){
        Edge &B=edge[h][j];int t=j*step,m=t+(h?0:step/2);
        B.neg=B.pos=0;
        for(int p=2;p<=3;p++){
            if(j>=n/2)B.neg+=C[t][4+p]-2*C[t+step][p]+3*err;
            else B.pos+=2*C[t][p]-C[t+step][4+p]+3*err;
        }
        for(int e=0;e<3;e++)for(int f=0;f<NF;f++){
            double left=0,right=0;
            for(int p=0;p<16;p++){
                left+=deriv[e][f][p][0]*(C[t][p]-C[m][p]+(h?0:err));
                right+=deriv[e][f][p][1]*(C[m][p]-C[t+step][p]+err);
            }
            B.extra[e][f]=max(left,right)/12;
        }
    }
}
struct Sweep{
    Bound T[125];
    double x,y,base,top;
    int pos;
    Sweep(int a,int b,int cap):x(cs(a)),y(cs(b)),base(cs(cap)),top(cs(b-a)),pos(cap){
        for(int i=0;i<5;i++)for(int j=0;j<5;j++)for(int k=0;k<5;k++){
            auto &U=T[25*i+5*j+k];
            if((i==4)+(j==4)+(k==4)>=2){
                double u=i==4&&j==4&&k==4?1/r:min({i,j,k})+1.; U={u,u};
            }else if(k==4||i==4||j==4){
                if(j!=4){
                    double u=k==4?C[a][4*i+j]:C[b][4*j+k];
                    U={u-err,u+err};
                }
            }else{
                double p=C[cap][4*i+k],q=C[a][4*i+j]+C[b][4*j+k]-(j+1);
                double low,high;
                if(a+b<=A){
                    double v=z[j]*sn[cap]-z[i]*sn[b]-z[k]*sn[a];
                    low=high=v>0?p:q;
                    if(abs(v)<=pad){low=min(p,q);high=max(p,q);}
                }else{
                    double v=z[j]*sn[cap]+z[i]*sn[b]+z[k]*sn[a];
                    double either=max(0.,p+q-(i+k+2)+1/r);
                    low=v>pad?either:0; high=v< -pad?0:either;
                }
                U={low-5*err,high+5*err};
            }
        }
    }
    void step(int to){
        // Integrate the conditional probability against the positive pair measure.
        double t1=cs(pos),t2=cs(to),mid=(t1+t2)*.5,rad=(t2-t1)*.5;
        double dl=1-max(sq(t1),sq(t2))-pad,dh=1-(t1*t2>0?min(sq(t1),sq(t2)):0)+pad;
        double hl=(t1-base)*(top-t1),hr=(t2-base)*(top-t2),h=(top+base)*.5;
        double low=min(hl,hr)-pad,high=(t1<=h&&h<=t2?sq(top-base)*.25:max(hl,hr))+pad;
        double sm=low>0&&dl>0?sqrt(low*dl):0,lg=sqrt(high*dh);
        assert(lg>0&&lg>=sm);
        for(int i=0;i<4;i++)for(int k=0;k<4;k++){
            double mass=C[to][4*i+k]-C[pos][4*i+k];
            assert(mass>=0);
            if(!mass)continue;
            double p=y*z[i]+x*z[k],q=(x-y*mid)*z[i]+(y-x*mid)*z[k];
            for(int j=0;j<4;j++){
                double u=z[j]*(1-sq(mid))-q;
                double dv=rad*(abs(p-2*mid*z[j])+rad*abs(z[j]))+pad;
                double a=u-dv,b=u+dv;
                double lo=(a<0&&!sm)?0:cdf(a/(a<0?sm:lg))-1e-7;
                double hi=(b>0&&!sm)?1:cdf(b/(b>0?sm:lg))+1e-7;
                auto &U=T[25*i+5*j+k];
                U.lo+=mass*max(0.,lo);U.hi+=mass*min(1.,hi);
            }
        }
        pos=to;
    }
    void move(int to,int stride){
        while(pos>to)step(pos-stride);
        assert(pos==to);
        for(int i=0;i<4;i++)for(int k=0;k<4;k++){
            double v=C[to][4*i+k];T[25*i+20+k]={v-err,v+err};
        }
    }
    double upper(int f){
        double t=0;
        for(auto m:terms[f])t+=m.coef*(m.coef>0?T[m.id].hi:T[m.id].lo);
        return t/12;
    }
};

struct Test{
    int angle[3];double M[3],Q,need;
    bool covered(int i,int u,int v){
        int j=(i+1)%3,k=(i+2)%3;
        int t[3];t[i]=u;t[j]=max(u,angle[i]-v);t[k]=max(u,angle[k]-v);
        double loss=0;
        for(int d=0;d<3;d++)loss+=.5*max(0.,M[d]-G[0][t[d]]);
        loss+=(2./3)*max(0.,Q-G[1][t[0]]);
        if(loss>=need)return true;
        if(v-u<=A/2048)return false;
        int mid=(u+v)/2;
        return covered(i,u,mid)&&covered(i,mid,v);
    }
    bool check(Sweep &s,int n,int a,int b,int c,int cap){
        Edge *E[3]={&edge[0][a],&edge[0][b],&edge[c==cap][c]};
        auto up=[&](int f){
            return s.upper(f)+E[0]->extra[0][f]+E[1]->extra[1][f]+E[2]->extra[2][f]+1e-7;
        };
        need=up(0)-goal+1e-7;
        if(need<=0)return true;
        for(int i=0;i<3;i++){
            int k=(i+2)%3;
            M[i]=max({0.,-up(1+i)-E[i]->neg-E[k]->neg,-up(4+i)-E[i]->pos-E[k]->pos});
        }
        Q=max(0.,-up(7)-1);
        angle[0]=a*(A/n);angle[1]=b*(A/n);angle[2]=c*(A/n);
        for(int i=0;i<3;i++)if(!covered(i,0,A/2))return false;
        return true;
    }
};
using Cell=array<int,3>;
bool valid(int i,int j,int k,int n){
    return i<=j&&j<=k&&k<=min(i+j+1,2*n-i-j-1);
}
bool verify(int idx,int maxn,int resolution){
    prepare();vector<Cell> cells;
    for(int i=0;i<32;i++)for(int j=i;j<32;j++)for(int k=j;k<32;k++)
        if(valid(i,j,k,32))cells.push_back({i,j,k});
    double start=omp_get_wtime();long long total=0;
    for(int n=32;n<=maxn;n*=2){
        edges(n);
        vector<int> groups;
        for(int m=0;m<(int)cells.size();m++)
            if(!m||cells[m][0]!=cells[m-1][0]||cells[m][1]!=cells[m-1][1])groups.push_back(m);
        int rows=groups.size();groups.push_back(cells.size());
        int step=A/n,stride=A/max(resolution,4*n);
        vector<char> fail(cells.size());
        #pragma omp parallel for schedule(dynamic,4)
        for(int row=0;row<rows;row++){
            int a=cells[groups[row]][0],b=cells[groups[row]][1];
            int cap=min(a+b+1,2*n-a-b-1);
            Sweep s(a*step+step/2,b*step+step/2,cap*step);
            Test t;
            for(int m=groups[row+1]-1;m>=groups[row];m--){
                int c=cells[m][2];
                s.move(c*step+(c==cap?0:step/2),stride);
                fail[m]=!t.check(s,n,a,b,c,cap);
            }
        }
        total+=cells.size();
        int count=0;
        vector<Cell> next;
        for(int m=0;m<(int)cells.size();m++)if(fail[m]){
            auto [a,b,c]=cells[m];count++;
            if(n==maxn){
                if(count<=5)cout<<" left "<<a<<" "<<b<<" "<<c<<endl;
                continue;
            }
            for(int i:{2*a,2*a+1})for(int j:{2*b,2*b+1})for(int k:{2*c,2*c+1})
                if(valid(i,j,k,2*n))next.push_back({i,j,k});
        }
        cout<<"  n="<<n<<" rows="<<rows<<" cells="<<cells.size()<<" unresolved="<<count
            <<" time="<<omp_get_wtime()-start<<endl;
        if(!count){
            cout<<"OK "<<idx<<" "<<setprecision(16)<<4*l<<" "<<4*r<<" "<<goal<<" "<<total<<" "<<n<<endl;
            return true;
        }
        if(n<maxn)assert(!next.empty());
        sort(next.begin(),next.end());cells.swap(next);
    }
    cout<<"FAILED "<<idx<<endl;
    return false;
}
int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559);
    assert(fegetround()==FE_TONEAREST);
    ifstream file("kernel.dat",ios::binary);
    load(file,sn);load(file,om);load(file,xp);load(file,normal);
    differences();
    int first=argc>1?stoi(argv[1]):1,last=argc>2?stoi(argv[2]):121;
    int n=argc>3?stoi(argv[3]):1024, mesh=argc>4?stoi(argv[4]):1024;
    assert(n>=32&&n<=4096&&(n&(n-1))==0&&mesh>=128&&mesh<=A&&(mesh&(mesh-1))==0);
    ifstream f("levels.dat",ios::binary);bool ok=true;
    assert(first>=1&&first<=last&&last<=121);
    for(int i=1;i<=last;i++){
        double values[10];load(f,values);
        r=values[0];l=values[1];
        copy_n(values+2,4,z);copy_n(values+6,2,w);copy_n(values+8,2,zl);
        if(i>=first){
            cout<<setprecision(9)<<"level "<<i<<" q="<<4*r<<endl;
            if(!verify(i,n,mesh))ok=false;
        }
    }
    if(last==121)assert(f.peek()==EOF);
    return !ok;
}
