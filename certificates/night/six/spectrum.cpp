#include "geometry.hpp"
int single[N][N];
struct Extra {int P[5][3][N],low[3][N],H[4][G][N],R[4][3][N];} extra[4];
struct NewPrice: Cost {
    int H[4]{},R[4]{-S,-S,-S,-S};
    void init3(int i,int h,int g,Extra& data){
        int r=g%3,m=g/3;
        for(int a=i;a<=min(i+h,N-1);++a){
            for(int j=0;j<5;++j){
                core[j]=max(core[j],lut.out[j][m][a]);
                remainder[j]=max(remainder[j],data.P[j][r][a]);
                if(j<4){H[j]=max(H[j],data.H[j][m][a]);R[j]=max(R[j],data.R[j][r][a]);}
            }
            third=max(third,lut.out[5][m][a]);psi=max(psi,lut.out[6][m][a]);
            stand=max(stand,lut.out[7][m][a]);low=max(low,data.low[r][a]);
        }
    }
};
NewPrice table[4][3*G][N][8];
int improved(const NewPrice&a,const NewPrice&b,int cap=2*S,int left=2*S,int right=2*S){
    int q=gain(a,b,cap,left,right);
    for(int j=0;j<4;++j)q=min({q,a.H[j]+b.third+b.R[j],b.H[j]+a.third+a.R[j]});
    return q;
}
constexpr int bins[]={44,55,70,90};
constexpr int L=sizeof(bins)/sizeof(int);
int peak[L][L][L][L][L][L]{};
struct Search: Geometry {
    void prepare(int a,int b){
        points.clear();
        auto &rates=table[T<58?0:T<74?1:T<92?2:3];
        int t=lut.F[d];
        if(T==240){
            t=max(t,min(single[120][120],improved(rates[a][120][0],rates[b][120][0])));
        }
        points.push_back({0,0,-1,t});
        int prev=-1,last=-1;
        for(auto C:cells){
            if(C.x!=prev)last=-1;
            prev=C.x;
            int aa=C.side==2?b:a,bb=C.side==2?a:b;
            int value=min({C.ub,single[C.i][C.j],improved(rates[aa][C.i][C.h],
                                    rates[bb][C.j][C.k],C.cap,C.left,C.right)});
            if(value>max(last,t)){
                points.push_back({C.x,C.z,C.side,value});
                last=value;
            }
        }
        auto cmp=[](Node x,Node y){return x.p>y.p;};
        sort(points.begin(),points.end(),cmp);
    }
    int need(Node a,Node b,int distance)const{
        if(a.side<0||b.side!=a.side)return 0;
        return max(0,distance*distance-square(abs(a.x-b.x)+w));
    }
    int limit(Node a,Node b)const{
        if(a.side<0||b.side!=a.side)return L-1;
        int high=square(abs(a.x-b.x)+w)+square(a.z+b.z);
        int j=L-1;
        while(j>=0&&square(bins[j])>high)--j;
        return j;
    }
    static constexpr int H=L-1;
    void improve(int a,int b,int c,int d,int e,int f,int p){
        if(peak[a][b][c][d][e][f]>=p)return;
        for(int i=0;i<=a;++i)for(int j=0;j<=b;++j)for(int k=0;k<=c;++k)
         for(int l=0;l<=d;++l)for(int m=0;m<=e;++m)for(int n=0;n<=f;++n){
          int &u=peak[i][j][k][l][m][n];u=max(u,p);
         }
    }
    void work(){
        int &minval=peak[H][H][H][H][H][H];
        for(int i0=0;i0<int(points.size());++i0){
            Node v=points[i0];
            if(4*v.p<=minval)break;
            for(int j0=i0;j0<int(points.size());++j0){
                Node x=points[j0];
                int upper=v.p+3*x.p;
                if(upper<=minval)break;
                int i=limit(v,x);if(i<0)continue;
                if(upper<=peak[i][H][H][H][H][H])continue;
                int a=need(v,x,bins[0]);
                for(int k0=j0;k0<int(points.size());++k0){
                    Node y=points[k0];int total=v.p+x.p+2*y.p;
                    if(total<=peak[i][H][H][H][H][H])break;
                    int j=limit(v,y);if(j<0)continue;
                    if(total<=peak[i][j][H][H][H][H])continue;
                    int k=limit(x,y);if(k<0)continue;
                    if(total<=peak[i][j][k][H][H][H])continue;
                    int b=need(v,y,bins[0]),c=need(x,y,bins[0]);
                    int t=square(v.z)+square(x.z)+square(y.z);
                    if(a+b+c>3*t)continue;
                    for(int l0=k0;l0<int(points.size());++l0){
                        Node z=points[l0];int val=total-y.p+z.p;
                        if(val<=peak[i][j][k][H][H][H])break;
                        int l=limit(v,z);if(l<0)continue;
                        if(val<=peak[i][j][k][l][H][H])continue;
                        int m=limit(x,z);if(m<0)continue;
                        if(val<=peak[i][j][k][l][m][H])continue;
                        int n=limit(y,z);if(n<0)continue;
                        if(val<=peak[i][j][k][l][m][n])continue;
                        int f=need(v,z,bins[0]),g=need(x,z,bins[0]),h=need(y,z,bins[0]);
                        int u=t+square(z.z);
                        if(a+f+g>3*(u-square(y.z))||b+f+h>3*(u-square(x.z))||
                            c+g+h>3*(u-square(v.z))||a+b+c+f+g+h>4*u)continue;
                        improve(i,j,k,l,m,n,val);
                    }
                }
            }
        }
    }
    void verify(){
        cells.clear();
        if(T<240)geometry(0);else {geometry(1);geometry(2);}
        for(int a=0;a<3*G;++a)for(int b=a;b<3*G;++b){
            prepare(a,b);
            work();
        }
        if(T%20==0)cerr<<"T "<<T<<" peak "<<peak[H][H][H][H][H][H]<<endl;
    }
};
int main(int argc,char**argv){
    assert(argc==2);
    ifstream f(argv[1],ios::binary);
    f.read(reinterpret_cast<char*>(&lut),sizeof(lut));
    f.read(reinterpret_cast<char*>(&single),sizeof(single));
    f.read(reinterpret_cast<char*>(&extra),sizeof(extra));assert(f&&f.peek()==EOF);
    Search s{};
    s.w=2;s.d=60;s.improve(L-1,L-1,L-1,L-1,L-1,L-1,1845000);
    for(int a=0;a<4;++a)for(int g=0;g<3*G;++g)for(int k=0;k<N;++k)for(int w=0;w<8;++w)
        table[a][g][k][w].init3(k,w,g,extra[a]);
    for(s.T=240;s.T>=0;s.T-=s.w)s.verify();
    for(int a=0;a<L;++a)for(int b=0;b<L;++b)for(int c=0;c<L;++c)
     for(int d=0;d<L;++d)for(int e=0;e<L;++e)for(int f=0;f<L;++f)
        cout<<a<<","<<b<<","<<c<<","<<d<<","<<e<<","<<f<<","<<peak[a][b][c][d][e][f]<<"\n";
}
