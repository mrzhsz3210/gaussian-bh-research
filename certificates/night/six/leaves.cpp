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
constexpr int bins[]={30,44,55,70,90};
constexpr int L=sizeof(bins)/sizeof(int);
int peak[L][L][L]{},bound[N];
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

            value=min(value,bound[max(C.i,C.j)]);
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
    void improve(int i,int j,int k,int val){
        if(peak[i][j][k]>=val)return;
        for(int a=0;a<=i;++a)for(int b=0;b<=j;++b)for(int c=0;c<=k;++c){
            int p=max(peak[a][b][c],val);
            peak[a][b][c]=peak[a][c][b]=peak[b][a][c]=peak[b][c][a]=peak[c][a][b]=peak[c][b][a]=p;
        }
    }
    void update(int i,int j,int k,Node v,Node x,Node y,int val){
        if(peak[i][j][k]>=val)return;
        int a=need(v,x,bins[i]),b=need(v,y,bins[j]),c=need(x,y,bins[k]);
        int r=square(v.z),s=square(x.z),t=square(y.z);
        auto impossible=[](int p,int q,int u,int M,int n,int l){
            int d=p+q-2*M-n-l;
            return d>0&&1LL*d*d>4LL*M*(2*(n+l)-u);
        };
        if(a+b+c<=3*(r+s+t)&&!impossible(a,b,c,r,s,t)&&!impossible(a,c,b,s,r,t)&&!impossible(b,c,a,t,r,s)){
            improve(i,j,k,val);return;
        }
        if(a&&i)update(i-1,j,k,v,x,y,val);
        if(b&&j)update(i,j-1,k,v,x,y,val);
        if(c&&k)update(i,j,k-1,v,x,y,val);
    }
    void work(){
        int &minval=peak[H][H][H];
        for(int i0=0;i0<int(points.size());++i0){
            Node v=points[i0];
            if(3*v.p<=minval)break;
            for(int j0=i0;j0<int(points.size());++j0){
                Node x=points[j0];int upper=v.p+2*x.p;
                if(upper<=minval)break;
                int i=limit(v,x);if(i<0)continue;
                if(upper<=peak[i][H][H])continue;
                for(int k0=j0;k0<int(points.size());++k0){
                    Node y=points[k0];int total=v.p+x.p+y.p;
                    if(total<=peak[i][H][H])break;
                    int j=limit(v,y);if(j<0)continue;
                    if(total<=peak[i][j][H])continue;
                    int k=limit(x,y);if(k<0)continue;
                    if(total<=peak[i][j][k])continue;
                    update(i,j,k,v,x,y,total);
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
        if(T%20==0)cerr<<"T "<<T<<" peak "<<peak[H][H][H]<<endl;
    }
};
int main(int argc,char**argv){
    assert(argc==2);
    ifstream f(argv[1],ios::binary);
    f.read(reinterpret_cast<char*>(&lut),sizeof(lut));
    f.read(reinterpret_cast<char*>(&single),sizeof(single));
    f.read(reinterpret_cast<char*>(&extra),sizeof(extra));
    f.read(reinterpret_cast<char*>(&bound),sizeof(bound));assert(f&&f.peek()==EOF);
    Search s{};
    s.w=2;s.d=80;s.improve(L-1,L-1,L-1,1400000);
    for(int a=0;a<4;++a)for(int g=0;g<3*G;++g)for(int k=0;k<N;++k)for(int w=0;w<8;++w)
        table[a][g][k][w].init3(k,w,g,extra[a]);
    for(s.T=240;s.T>=0;s.T-=s.w)s.verify();
    for(int i=0;i<L;i++)for(int j=0;j<L;j++)for(int k=0;k<L;k++)cout<<i<<","<<j<<","<<k<<","<<peak[i][j][k]<<"\n";
}


