// Clustered pair + two distant singles. Certificate check.
#include "../six/geometry.hpp"
#include <string>
#include <cstdint>
struct Auxiliary {int A[2][G][N],B[N][N];} aux[3];
int layers[2][2][N];
struct Box{
    int x,y,z,side,value,first,second,span,j;
    int last=0;
};
struct CostLine{int l,h,q,r,d,m[4],s[40];};
vector<CostLine> lines;
int commonX[121][G][G],charge[40],terms,alpha[40],beta[40],gamma_[40],delta_[40],excess_table[N];
#include "hpeak.hpp"
#include "sur.hpp"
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
int radial_gain(const NewPrice&a,const NewPrice&b,int cap=2*S,int left=2*S,int right=2*S){
    int q=gain(a,b,cap,left,right);
    for(int j=0;j<4;++j)q=min({q,a.H[j]+b.third+b.R[j],b.H[j]+a.third+a.R[j]});
    return min({q,a.near+b.far,b.near+a.far,a.n3+b.f3,b.n3+a.f3});
}

int chord[25][G][N];
struct Search: Geometry{
    int factor(int a,int i,int h,int z,const Cost& A,const Cost& B)const{
        int u=2000000;
        for(int k=0;k<5;k++)u=min(u,A.core[k]+B.remainder[k]);
        if(i+h>=120)return u;
        int c=min(24,T*(z-w)/(5*(i+h+1)));
        int v=0;
        for(int t=i;t<=i+h;t++)v=max(v,chord[c][a/3][t]);
        return min(u,v);
    }
    int improved(int a,int b,const Cell& c){
        const auto& R=table[T<62?0:T<78?1:T<92?2:3];
        const auto& A=R[a][c.i][c.h]; const auto& B=R[b][c.j][c.k];
        int x=radial_gain(A,B,c.cap,c.left,c.right);
        int f=factor(a,c.i,c.h,c.z,A,B),g=factor(b,c.j,c.k,c.z,B,A);
        if(c.side)return min(x,f+g);
        const auto& H=held.saved[(c.x+80)/2*40+(80-c.z)/2];
        return min({x,H.high[a/3][b/3],min(f,A.core[0]+H.loss[0][a/3])+min(g,B.core[0]+H.loss[1][b/3])-H.low[a/3][b/3]});
    }

    CostLine price;
    struct Pt {int x,z,side,p,j;};
    vector<Pt> sites;
    int upper(int a,int b,int i,int j){
        auto& p=aux[0];
        return min(500000,p.A[0][a/3][i]+p.A[0][b/3][j])+min(333334,p.A[1][a/3][i]+p.A[1][b/3][j]);
    }
    vector<Box> tree;
    int best,ga,gb,xfee;
    array<Box,4> config;
    int build(int left,int right){
        auto i=sites.begin()+left,j=sites.begin()+right;
        int x=500,y=-500,z=0,r=500,p=0,p2=0,side=i->side;
        for(auto k=i;k!=j;k++){
            x=min(x,k->x);y=max(y,k->x);z=max(z,k->z);r=min(r,k->z);p=max(p,k->p);p2=max(p2,k->j);
        }
        int id=tree.size();
        tree.push_back({x,y+w,z,side,p,-1,-1,y-x+z-r,p2});
        if(right-left>1){
            int mid=(left+right)/2;
            if(y-x>=z-r)
                nth_element(i,sites.begin()+mid,j,[](Pt a,Pt b){return a.x<b.x;});
            else nth_element(i,sites.begin()+mid,j,[](Pt a,Pt b){return a.z<b.z;});
            int a=build(left,mid),b=build(mid,right);
            tree[id].first=a;tree[id].second=b;tree[id].last=int(tree.size())-1;
        }
        return id;
    }
    int parent(int a,int b){
        if(b<0)return a;
        if(a<0)return b;
        int id=tree.size();
        tree.push_back({0,0,d,-2,max(tree[a].value,tree[b].value),a,b,2000,max(tree[a].j,tree[b].j)});
        return id;
    }
    int prepare(int a,int b){
        tree.clear();xfee=commonX[T/2][a/3][b/3];
        int t=lut.F[d];
        if(T==240)t=max(t,min(aux[0].B[120][120],radial_gain(table[3][a][120][0],table[3][b][120][0])));
        tree.push_back({0,0,d,-1,t,-1,-1,0,0});
        int root=0;
        for(int side=T==240?1:0;side<=(T==240?2:0);side++){
            sites.clear();
            int prev=-1,last=-1;
            for(const auto& C:cells)if(C.side==side){
                if(C.x!=prev)last=-1;
                prev=C.x;
                int aa=C.side==2?b:a,bb=C.side==2?a:b;
                int value=min({more.get(aa/3*2,bb/3*2,C),666667+excess_table[max(C.i,C.j)],improved(aa,bb,C),C.ub,upper(aa,bb,C.i,C.j),aux[0].B[C.i][C.j]});
                if(value>max(last,t)){
                    sites.push_back({C.x,C.z,C.side,value,0});
                    last=value;
                }
            }
            if(!sites.empty())root=parent(root,build(0,sites.size()));
        }
        return root;
    }
    struct Limit{int a,c,k;};
    Limit active[40];int total;
    void reduce(){
        int n[7][7]{};
        total=0;
        for(int i=0;i<terms;i++){
            int a=alpha[i],c=gamma_[i];
            int &j=n[a][c];
            int k=8*price.s[i]+charge[i]*xfee;
            if(!j){j=++total;active[j-1]={2*a,2*c,k};}
            else active[j-1].k=min(active[j-1].k,k);
        }
    }
    int eval(int pair,int singles)const{
        int v=8*10000000;
        for(int j=0;j<total;j++){
            auto z=active[j];
            v=min(v,z.k+pair*z.a+singles*z.c);
            if(v<=8*goal)return goal;
        }
        return (v+7)/8;
    }
    int need(const Box& a,const Box& b,int dist)const{
        if(a.side<0||a.side!=b.side)return 0;
        int u=max(a.y-b.x,b.y-a.x);
        return max(0,dist*dist-u*u);
    }

    bool bad_triangle(const Box& A,const Box& B,const Box& C,int ab,int ac,int bc)const{
        if(A.side<0||B.side<0||C.side<0||A.side!=B.side||A.side!=C.side)return false;
        int64_t x=A.z,y=B.z,z=C.z;
        int64_t p=x*x+y*y-ab,q=x*x+z*z-ac,r=y*y+z*z-bc;
        if(p*z+q*y>=0 || p*z+r*x>=0 || q*y+r*x>=0)return false;
        if(p*q<=2*x*x*r)return false;
        return 4*x*x*y*y*z*z+p*q*r<x*x*r*r+y*y*q*q+z*z*p*p;
    }
    long long steps=0;
    void search(array<int,4> ids,int a,int b){
        if(best>goal)return;
        steps++;
        const auto&A=tree[ids[0]],&B=tree[ids[1]],&C=tree[ids[2]],&D=tree[ids[3]];
        // Within either pair we may order the leaves by their tree indices.
        // Only prune within one ordinary subtree (union nodes are appended last).
        if(price.m[0]==price.m[1]&&price.m[2]==price.m[3]&&A.side>=0&&A.side==B.side&&ids[0]>max(B.last,ids[1]))return;
        if(price.m[0]==price.m[2]&&price.m[1]==price.m[3]&&C.side>=0&&C.side==D.side&&ids[2]>max(D.last,ids[3]))return;
        if(A.side>=0&&B.side>=0){
            if(A.side==B.side&&max(A.x-B.y,B.x-A.y)>price.h)return;
            if(A.side!=B.side&&240-A.y-B.y>price.h)return;
        }
        if(C.side>=0&&D.side>=0){
            if(C.side==D.side&&max(C.x-D.y,D.x-C.y)>price.r)return;
            if(C.side!=D.side&&240-C.y-D.y>price.r)return;
        }
        int cap=eval(A.value+B.value,C.value+D.value);
        if(cap<=best)return;
        int width=0,which=-1,tot=0,need2[4][4]{};
        for(int i=0;i<4;i++){
            const auto&u=tree[ids[i]];
            int high=u.side<0?2000:u.span+1;
            if(u.first>=0&&high>width){width=high;which=i;}
            tot-=4*square(u.z);
            for(int j=0;j<i;j++){
                const auto&v=tree[ids[j]];
                int req=need(u,v,i==1?price.l:j==2?price.q:price.m[2*(i-2)+j]);
                if(req>square(u.z+v.z))return;
                need2[i][j]=req;tot+=req;
            }
        }

        if(tot>0)return;
        for(int k=2;k<4;k++)for(int j=1;j<k;j++)for(int i=0;i<j;i++){
            if(bad_triangle(tree[ids[i]],tree[ids[j]],tree[ids[k]],need2[j][i],need2[k][i],need2[k][j]))return;
        }
        if(which<0){
            best=cap;config={A,B,C,D};ga=a;gb=b;
            return;
        }
        int v=ids[which];
        int i=tree[v].first,j=tree[v].second;
        if(tree[i].value<tree[j].value)swap(i,j);
        ids[which]=i;search(ids,a,b);
        ids[which]=j;search(ids,a,b);
    }
    int high[100]{},goal;
    void run(int from,int to,int step,int lower){
        goal=lower; d=80;
        for(int origin=from;origin<=to;origin+=step){
            int tests=0,total=0;
            T=origin;w=2;
            cells.clear();
            if(T==240){geometry(1);geometry(2);}else geometry(0);
            held.tables(cells,T);
            vector<array<int,3>> remaining;
            for(int a=0;a<3*G;a++)for(int b=a;b<3*G;b++){
                int root=prepare(a,b);
                for(int i=0;i<int(lines.size());i++){
                    price=lines[i];reduce();best=lower;
                    search({root,root,root,root},a,b);
                    if(best>lower)remaining.push_back({a,b,i});
                    total++;
                }
            }
            for(T=origin;T<=min(origin+1,240)&&!remaining.empty();T++){
                w=1;
                cells.clear();
                if(T==240){geometry(1);geometry(2);}else geometry(0);
                int root=-1,pa=-1,pb=-1;
                for(auto [a,b,i]:remaining){
                    if(a!=pa||b!=pb){pa=a;pb=b;root=prepare(a,b);}
                    price=lines[i];reduce();best=lower;
                    search({root,root,root,root},a,b);
                    tests++;
                    if(best>lower){
                        high[i]=max(high[i],best);
                        cout<<T<<" cell "<<i<<" best "<<best<<" gates "<<a<<' '<<b;
                        for(auto u:config)cout<<" ["<<u.x<<','<<u.z<<','<<u.side<<','<<u.value<<","<<u.j<<"]";
                        cout<<endl;
                    }
                }
            }
            cerr<<"T "<<origin<<" coarse "<<total<<" rechecked "<<tests<<" steps "<<steps<<endl;
        }
        for(int i=0;i<int(lines.size());i++)cout<<"MAX "<<i<<' '<<max(lower,high[i])<<endl;
    }
};
int main(int argc,char**argv){
    static_assert(sizeof(int)==4);
    assert(argc==7);
    ifstream f(argv[6],ios::binary);
    f.read(reinterpret_cast<char*>(&lut),sizeof(lut));f.read(reinterpret_cast<char*>(&aux),sizeof(aux));
    f.read(reinterpret_cast<char*>(&layers),sizeof(layers));assert(f&&f.peek()==EOF);
    ifstream r("project.bin",ios::binary);
    ifstream co("comm.bin",ios::binary);co.read(reinterpret_cast<char*>(&commonX),sizeof(commonX));assert(co&&co.peek()==EOF);
    Data head; int bounds[N];
    auto read=[&](auto& block){r.read(reinterpret_cast<char*>(&block),sizeof(block));};
    read(head);read(single);read(extra);read(bounds);read(capR);read(correction);read(farQ);
    assert(r&&r.peek()==EOF);
    for(int a=0;a<4;++a)for(int g=0;g<3*G;++g)for(int k=0;k<N;++k)for(int w=0;w<8;++w)
        table[a][g][k][w].init3(k,w,g,extra[a]);
    CostLine c{};
    ifstream in(argv[1]);
    in>>terms; assert(in&&0<terms&&terms<40);
    for(int i=0;i<terms;i++){
        in>>alpha[i]>>beta[i]>>gamma_[i]>>delta_[i]>>charge[i];
        assert(in&&beta[i]==0&&delta_[i]==0&&charge[i]>=0&&charge[i]<=8);
        assert(in&&0<=alpha[i]&&alpha[i]<=6&&0<=beta[i]&&beta[i]<=6);
        assert(0<=gamma_[i]&&gamma_[i]<=6&&0<=delta_[i]&&delta_[i]<=6);
    }
    while(in>>c.l>>c.h>>c.q>>c.r>>c.d>>c.m[0]>>c.m[1]>>c.m[2]>>c.m[3]){
        assert(0<=c.l&&c.l<c.h&&c.h<=90&&c.d<=90);
        for(int i=0;i<terms;i++){
            in>>c.s[i];assert(in&&abs(c.s[i])<10000000);
        }
        lines.push_back(c);
    }
    assert(in.eof()&&!lines.empty()&&lines.size()<100);
    ifstream e("excess.txt"); for(int&i:excess_table)e>>i; assert(e); ifstream u("chord.bin",ios::binary);u.read(reinterpret_cast<char*>(&chord),sizeof(chord));assert(u);
    held.load();more.load();Search s{};s.run(stoi(argv[2]),stoi(argv[3]),stoi(argv[4]),stoi(argv[5]));
}




