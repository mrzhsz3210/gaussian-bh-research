#include "geometry.hpp"
struct Auxiliary {int A[2][G][N],B[N][N];} aux[3];
int layers[2][2][N];
constexpr int bins[]={0,6,12,20,30,44,55,70,90};
constexpr int L=sizeof(bins)/sizeof(int);
int peak[L][L][L]{};
struct Search: Geometry {
    vector<Node> copies;
    int m;
    int replica(int a,int b,int i,int j,int u,int v){
        auto &p=aux[m-1];
        return min({p.B[i][j],min(p.A[0][a/2][i],p.A[0][b/2][j])+
                min(m==3?600000:500000,p.A[1][a/2][i]+p.A[1][b/2][j]),
                layers[m-2][0][u]+layers[m-2][1][v]});
    }
    void prepare(int a,int b){
        points.clear();copies.clear();
        int t=lut.F[d],k=layers[m-2][0][d]+layers[m-2][1][d];
        if(T==240){
            t=max(t,min(aux[0].B[120][120],gain(prices[a][120][0],prices[b][120][0])));
            k=max(k,replica(a,b,120,120,0,0));
        }
        points.push_back({0,0,-1,t});copies.push_back({0,0,-1,k});
        int prev=-1,last=-1,other=-1;
        for(auto C:cells){
            if(C.x!=prev)last=other=-1;
            prev=C.x;
            int aa=C.side==2?b:a,bb=C.side==2?a:b;
            int value=min({C.ub,aux[0].B[C.i][C.j],gain(prices[aa][C.i][C.h],
                                    prices[bb][C.j][C.k],C.cap,C.left,C.right)});
            int j=replica(aa,bb,C.i,C.j,C.u,C.v);
            if(value>max(last,t)){
                points.push_back({C.x,C.z,C.side,value});
                last=value;
            }
            if(j>max(other,k)){
                copies.push_back({C.x,C.z,C.side,j});other=j;
            }
        }
        auto cmp=[](Node x,Node y){return x.p>y.p;};
        sort(points.begin(),points.end(),cmp);
        sort(copies.begin(),copies.end(),cmp);
    }
    int need(Node a,Node b,int distance)const{
        if(a.side<0||b.side!=a.side)return 0;
        return max(0,distance*distance-square(abs(a.x-b.x)+w));
    }
    int limit(Node a,Node b)const{
        if(a.side<0||b.side!=a.side)return L-1;
        int high=square(abs(a.x-b.x)+w)+square(a.z+b.z);
        int j=L-1;
        while(square(bins[j])>high)--j;
        return j;
    }
    void improve(int i,int j,int k,int p){
        if(i>j)swap(i,j);
        if(peak[i][j][k]>=p)return;
        for(int a=0;a<=i;++a)
          for(int b=a;b<=j;++b)
            for(int c=0;c<=k;++c)peak[a][b][c]=max(peak[a][b][c],p);
    }
    void update(int i,int j,int k, Node v,Node x,Node y,int total){
        int low=min(i,j),high=max(i,j);
        if(peak[low][high][k]>=total)return;
        int n=need(v,x,bins[i]),q=need(x,y,bins[k]),r=need(v,y,bins[j]);
        if(n+q+r<=3*(square(v.z)+square(x.z)+square(y.z))){
            improve(low,high,k,total);
            return;
        }
        if(n)update(i-1,j,k,v,x,y,total);
        if(r)update(i,j-1,k,v,x,y,total);
        if(q)update(i,j,k-1,v,x,y,total);
    }
    void work(){
        int top=points[0].p;
        int &minval=m==3?peak[L-1][L-1][0]:peak[L-1][L-1][L-1];
        for(auto v:copies){
            if(v.p+(4-m)*top<=minval)break;
            int start=0;
            for(auto x:points){
                int c=start++;
                int upper=v.p+(4-m)*x.p;
                if(upper<=minval)break;
                int i=limit(v,x);
                if(m==3){
                    if(peak[i][i][0]<upper)improve(i,i,0,upper);
                    continue;
                }
                if(upper<=peak[i][L-1][L-1])continue;
                for(int k=c;k<int(points.size());++k){
                    Node y=points[k];int total=v.p+x.p+y.p;
                    if(total<=peak[i][L-1][L-1])break;
                    int j=limit(v,y);
                    if(total<=peak[min(i,j)][max(i,j)][L-1])continue;
                    int q=limit(x,y);
                    if(total<=peak[min(i,j)][max(i,j)][q])continue;
                    update(i,j,q,v,x,y,total);
                }
            }
        }
    }
    void verify(){
        cells.clear();
        if(T<240)geometry(0);else {geometry(1);geometry(2);}
        for(int a=0;a<2*G;++a)for(int b=a;b<2*G;++b){
            prepare(a,b);
            work();
        }
        if(T%20==0)cerr<<"T "<<T<<" peak "<<peak[L-1][L-1][m==2?L-1:0]<<endl;
    }
};
int main(int argc,char**argv){
    assert(argc==3);
    ifstream f(argv[1],ios::binary);
    f.read(reinterpret_cast<char*>(&lut),sizeof(lut));
    f.read(reinterpret_cast<char*>(&aux),sizeof(aux));
    f.read(reinterpret_cast<char*>(&layers),sizeof(layers));assert(f&&f.peek()==EOF);
    Search s{};
    s.m=stoi(argv[2]);assert(s.m==2||s.m==3);s.w=2;s.d=80;
    for(int g=0;g<2*G;++g)for(int k=0;k<N;++k)for(int w=0;w<8;++w)
        prices[g][k][w].init(k,w,g);
    for(s.T=240;s.T>=0;s.T-=s.w)s.verify();
    for(int a=0;a<L;++a)
      for(int b=a;b<L;++b)
        for(int c=0;c<L;++c)if(s.m==2||(a==b&&c==0))
            cout<<a<<","<<b<<","<<c<<","<<peak[a][b][c]<<endl;
}
