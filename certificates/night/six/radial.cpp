#include "geometry.hpp"
int single[N][N];
struct Extra {int P[5][3][N],low[3][N],H[4][G][N],R[4][3][N];} extra[4];
int capR[3][N],correction[G][N],farQ[G][N];
struct NewPrice: Cost {
    int near=0,far=-S,n3=0,f3=-S,H[4]{},R[4]{-S,-S,-S,-S};
    void init3(int i,int h,int g,Extra& data){
        int r=g%3,m=g/3;
        for(int a=i;a<=min(i+h,N-1);++a){
            for(int j=0;j<5;++j){
                core[j]=max(core[j],lut.out[j][m][a]);
                remainder[j]=max(remainder[j],data.P[j][r][a]);
                if(j<4){
                    H[j]=max(H[j],data.H[j][m][a]);
                    R[j]=max(R[j],j?min(data.R[j][r][a],capR[j-1][a]):data.R[j][r][a]);
                }
            }
            near=max(near,data.H[2][m][a]+correction[m][a]+data.P[1][r][a]);
            far=max(far,farQ[m][a]+min(data.R[2][r][a],capR[1][a]));
            n3=max(n3,data.H[3][m][a]+correction[m][a]+data.P[1][r][a]);
            f3=max(f3,farQ[m][a]+min(data.R[3][r][a],capR[2][a]));
            third=max(third,lut.out[5][m][a]);psi=max(psi,lut.out[6][m][a]);
            stand=max(stand,lut.out[7][m][a]);low=max(low,data.low[r][a]);
        }
    }
};
NewPrice table[4][3*G][N][8];
int improved(const NewPrice&a,const NewPrice&b,int cap=2*S,int left=2*S,int right=2*S){
    int q=gain(a,b,cap,left,right);
    for(int j=0;j<4;++j)q=min({q,a.H[j]+b.third+b.R[j],b.H[j]+a.third+a.R[j]});
    return min({q,a.near+b.far,b.near+a.far,a.n3+b.f3,b.n3+a.f3});
}
constexpr int gap=44,base=1882000;
int bound[N];
struct Search: Geometry {
    bool bad[23][23]{};
    bool possible(array<Node,4> v){
        int A=22,B=22,aa=-1,bb=-1;
        for(int u=0;u<4;++u)if(v[u].side>=0){
            auto k=v[u];
            int i=dist(max(-k.x,k.x+w),k.z);
            int j=k.side?120:dist(max(T+w-k.x,k.x+w-T),k.z);
            if(k.side==2)swap(i,j);
            if(i<22){if(aa>=0)return false;aa=u;A=i;}
            if(j<22){if(bb>=0)return false;bb=u;B=j;}
        }
        if(!bad[A][B])return false;
        if(aa>=0&&bb>=0&&aa!=bb){
            int x=-1,y=-1;
            for(int j=0;j<4;++j)if(j!=aa&&j!=bb){if(x<0)x=j;else y=j;}
            int best=0;
            for(int i=0;i<=A;++i)for(int j=0;j<=B;++j){
                int l=43-i,r=43-j,t=suffix[l][r];
                best=max(best,min(col[i][r],v[aa].p)+min(row[l][j],v[bb].p)+min(t,v[x].p)+min(t,v[y].p));
            }
            if(best<=base)return false;
        }
        int req[4][4]{},lo[4],hi[4];
        for(int i=0;i<4;++i){lo[i]=v[i].x;hi[i]=v[i].x+w;}
        for(int i=0;i<4;++i)for(int j=0;j<4;++j){
            if(v[i].side<0||v[j].side!=v[i].side||v[j].x<=v[i].x)continue;
            int q=square(gap)-square(v[i].z+v[j].z);
            int a=0,b=gap;
            if(q<=0)continue;
            while(a<b){int m=(a+b+1)/2;if(m*m<=q)a=m;else b=m-1;}
            req[i][j]=a;
        }
        for(int k=0;k<3;++k)for(int i=0;i<4;++i)for(int j=0;j<4;++j)if(req[i][j]){
            lo[j]=max(lo[j],lo[i]+req[i][j]);hi[i]=min(hi[i],hi[j]-req[i][j]);
            if(lo[j]>hi[j]||lo[i]>hi[i])return false;
        }
        int q[4][4]{},r[4];
        for(int i=0;i<4;++i){
            r[i]=square(v[i].z);
            for(int j=0;j<i;++j)if(v[i].side>=0&&v[i].side==v[j].side){
                q[i][j]=q[j][i]=max(0,square(gap)-square(max(hi[i]-lo[j],hi[j]-lo[i])));
                if(q[i][j]>square(v[i].z+v[j].z))return false;
            }
        }
        for(int i=0;i<4;++i)for(int j=0;j<4;++j)if(j!=i)for(int k=0;k<j;++k)if(k!=i){
            int A=r[i],B=2*r[i]+r[j]+r[k]-q[i][j]-q[i][k],C=2*(r[j]+r[k])-q[j][k];
            if(B<0&&1LL*B*B>4LL*A*C)return false;
        }
        return true;
    }
    // One table per pair of rank classes. Each radius index is capped at 120.
    int mat[N][N]{},suffix[N+1][N+1]{},col[N][N+1]{},row[N+1][N]{};
    void prepare(int a,int b){
        points.clear();
        auto &rates=table[T<62?0:T<78?1:T<92?2:3];
        int lowA=22,lowB=22,goal=base;
        bool fail=false;
        for(int i=N-1;i>=0;--i)for(int j=N-1;j>=0;--j){
            int x=0;
            if((i>=120||j>=120||i+j+2>=T) && (T>=240||abs(i-j)<=T+w+1)){
                x=min({single[i][j],bound[max(i,j)],improved(rates[a][i][0],rates[b][j][0])});
            }
            mat[i][j]=x;
            col[i][j]=max(x,col[i][j+1]);
            row[i][j]=max(x,row[i+1][j]);
            suffix[i][j]=max(col[i][j],suffix[i+1][j]);
        }
        // A minimum radius index of 22 means all four anchors lie at distance >= 22.
        for(int i=0;i<=22;++i)for(int j=0;j<=22;++j){
            int l=i<22?43-i:22,r=j<22?43-j:22;
            int v=suffix[l][r];
            int s=(i<22?col[i][r]:v)+(j<22?row[l][j]:v)+2*v;
            int t=(i<22?(j<22?mat[i][j]:col[i][j]):(j<22?row[i][j]:v))+3*v;
            bad[i][j]=(max(s,t)>goal)||(i&&bad[i-1][j])||(j&&bad[i][j-1]);
            if(max(s,t)>goal){fail=true;lowA=min(lowA,i);lowB=min(lowB,j);}
        }
        if(!fail)return;
        int t=lut.F[d];
        if(T==240){
            t=max(t,min(single[120][120],improved(rates[a][120][0],rates[b][120][0])));
        }
        points.push_back({0,0,-1,t});
        int prev=-1000,last=-1;
        for(auto C:cells){
            if(C.x!=prev)last=-1;
            prev=C.x;
            int aa=C.side==2?b:a,bb=C.side==2?a:b;
            int ii=max(C.i,C.side==2?lowB:lowA),jj=max(C.j,C.side==2?lowA:lowB);
            if(ii>C.i+C.h||jj>C.j+C.k)continue;
            int value=min({C.ub,single[ii][jj],improved(rates[aa][ii][C.i+C.h-ii],
                                    rates[bb][jj][C.j+C.k-jj],C.cap,C.left,C.right)});
            value=min(value,bound[max(ii,jj)]);
            if(value>max(last,t)){
                points.push_back({C.x,C.z,C.side,value});
                last=value;
            }
        }
        auto cmp=[](Node x,Node y){return x.p>y.p;};
        sort(points.begin(),points.end(),cmp);
    }
    int need(Node a,Node b)const{
        if(a.side<0||b.side!=a.side)return 0;
        return max(0,gap*gap-square(abs(a.x-b.x)+w));
    }
    bool feasible(){
        for(int i=0;i<int(points.size());++i){
            Node v=points[i];
            if(4*v.p<=base)break;
            for(int j=i;j<int(points.size());++j){
                Node x=points[j];
                if(v.p+3*x.p<=base)break;
                int a=need(v,x);
                if(a>square(v.z+x.z))continue;
                for(int k=j;k<int(points.size());++k){
                    Node y=points[k];int total=v.p+x.p+y.p;
                    if(total+y.p<=base)break;
                    int b=need(v,y),c=need(x,y);
                    if(b>square(v.z+y.z)||c>square(x.z+y.z))continue;
                    int t=square(v.z)+square(x.z)+square(y.z);
                    if(a+b+c>3*t)continue;
                    for(int l=k;l<int(points.size());++l){
                        Node z=points[l];
                        if(total+z.p<=base)break;
                        int f=need(v,z),g=need(x,z),h=need(y,z);
                        if(f>square(v.z+z.z)||g>square(x.z+z.z)||h>square(y.z+z.z))continue;
                        int u=t+square(z.z);
                        if(a+f+g>3*(u-square(y.z))||b+f+h>3*(u-square(x.z))||
                            c+g+h>3*(u-square(v.z))||a+b+c+f+g+h>4*u)continue;
                        if(possible({v,x,y,z}))return true;
                    }
                }
            }
        }
        return false;
    }
    void verify(){
        cells.clear();
        if(T<240)geometry(0);else {geometry(1);geometry(2);}
        for(int a=0;a<3*G;++a)for(int b=a;b<3*G;++b){
            prepare(a,b);
            if(feasible()){
                cerr<<"inconclusive at "<<T<<" ranks "<<a<<" "<<b<<endl;
                exit(1);
            }
        }
        if(T%20==0)cout<<"T "<<T<<" PASS"<<endl;
    }
};
int main(int argc,char**argv){
    assert(argc==2);
    ifstream f(argv[1],ios::binary);
    f.read(reinterpret_cast<char*>(&lut),sizeof(lut));
    f.read(reinterpret_cast<char*>(&single),sizeof(single));
    f.read(reinterpret_cast<char*>(&extra),sizeof(extra));
    f.read(reinterpret_cast<char*>(&bound),sizeof(bound));
    f.read(reinterpret_cast<char*>(&capR),sizeof(capR));
    f.read(reinterpret_cast<char*>(&correction),sizeof(correction));
    f.read(reinterpret_cast<char*>(&farQ),sizeof(farQ));assert(f&&f.peek()==EOF);
    Search s{};
    s.w=2;s.d=60;
    for(int a=0;a<4;++a)for(int g=0;g<3*G;++g)for(int k=0;k<N;++k)for(int w=0;w<8;++w)
        table[a][g][k][w].init3(k,w,g,extra[a]);
    for(s.T=240;s.T>=0;s.T-=s.w)s.verify();
    cout<<"PASS all 121 panels x 561 pairs, sum <= "<<base<<endl;
}
