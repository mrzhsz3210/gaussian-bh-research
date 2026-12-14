#include "geometry.hpp"
struct Search: Geometry {
    int best,goal,ga=-1,gb=-1;
    Node path[4],winner[4];
    void prepare(int a,int b){
        points.clear();
        int tail=lut.F[d];
        if(T==240)tail=max(tail,gain(prices[a][120][0],prices[b][120][0]));
        points.push_back({0,0,-1,tail});
        int prev=-1,last=-1;
        for(auto C:cells){
            if(C.x!=prev)last=-1;
            prev=C.x;
            int value=min(C.ub,gain(prices[C.side==2?b:a][C.i][C.h],
                                    prices[C.side==2?a:b][C.j][C.k],C.cap,C.left,C.right));
            if(value>max(last,tail)){
                points.push_back({C.x,C.z,C.side,value});
                last=value;
            }
        }
        sort(points.begin(),points.end(),[](Node x,Node y){return x.p>y.p;});
    }
    int radius[121]{};
    bool pack(){
        // For z < d/2, intervals of half-width sqrt(d*d/4-z*z)
        // about the longitudinal coordinates must have disjoint interiors.
        // Intersect over each coordinate box; round endpoints inward.
        int bestFree=0;
        vector<array<int,3>> intervals;
        int top=0;
        for(auto u:points){
            int h=radius[u.z];
            if(u.side<0||h<=w){bestFree=max(bestFree,u.p);continue;}
            int m=2*(u.x+2*d+(u.side==2?240+3*d:0));
            intervals.push_back({m+2*w-h,m+h,u.p});
            top=max(top,m+h);
        }
        int a[2][2400]{};
        assert(top<2400);
        for(int k=0;k<4;++k){
            int *v=a[k%2],*u=a[1-k%2];
            for(int i=0;i<=top;++i)u[i]=bestFree+v[i];
            for(auto q:intervals)u[q[1]]=max(u[q[1]],v[q[0]]+q[2]);
            for(int i=1;i<=top;++i)u[i]=max(u[i],u[i-1]);
        }
        return a[0][top]>best;
    }
    int need(Node a,Node b)const{
        if(a.side<0||b.side!=a.side)return 0;
        return max(0,d*d-square(abs(a.x-b.x)+w));
    }
    bool possible(int k)const{
        Node a=path[k];
        for(int j=0;j<k;++j)
            if(need(a,path[j])>square(a.z+path[j].z))return false;
        if(k<2)return true;
        // Sum of squared pair distances in transverse space.
        for(int j=0;j<k;++j)for(int i=0;i<j;++i){
            Node b=path[i],c=path[j];
            if(need(a,b)+need(b,c)+need(c,a)>3*(square(a.z)+square(b.z)+square(c.z)))
                return false;
        }
        if(k==3){
            int total=0;
            for(int j=0;j<=k;++j){
                total-=4*square(path[j].z);
                for(int i=0;i<j;++i)total+=need(path[i],path[j]);
            }
            if(total>0)return false;
        }
        return true;
    }
    void branch(int k,int value,int start){
        for(int j=start;j<int(points.size());++j){
            Node v=points[j];
            if(value+(4-k)*v.p<=best)return;
            path[k]=v;
            if(!possible(k))continue;
            if(k==3){
                best=value+v.p;
                copy(path,path+4,winner);
                return;
            }
            branch(k+1,value+v.p,j);
        }
    }
    int verify(){
        cells.clear();
        for(int z=0;z<d;++z)while(square(radius[z]+1)+4*z*z<=d*d)++radius[z];
        if(T<240)geometry(0);
        else {geometry(1);geometry(2);}
        int high=goal;
        for(int a=0;a<2*G;++a)for(int b=a;b<2*G;++b){
            best=high;
            prepare(a,b);
            if(pack())branch(0,0,0);
            if(best>high){
                high=best;ga=a;gb=b;
            }
        }
        if(high>goal){
            cout<<"OPEN T "<<T<<" grid "<<w<<" upper "<<high<<" groups "<<ga<<" "<<gb;
            for(Node n:winner) cout<<" ["<<n.x<<","<<n.z<<","<<n.side<<","<<n.p<<"]";
            cout<<endl;
        }
        return high;
    }
};
int main(int argc,char**argv){
    assert(argc==7);
    ifstream f(argv[1],ios::binary);
    f.read(reinterpret_cast<char*>(&lut),sizeof(lut));assert(f&&f.peek()==EOF);
    Search s{};
    s.d=stoi(argv[2]); s.w=stoi(argv[3]);s.goal=stoi(argv[4]);
    int start=stoi(argv[5]),end=stoi(argv[6]);
    assert(0<s.d&&s.d<N&&1<=s.w&&s.w<=2&&s.d%s.w==0);
    assert(0<=start&&start<=end&&end<=240&&(end-start)%s.w==0);
    for(int g=0;g<2*G;++g)for(int k=0;k<N;++k)for(int w=0;w<8;++w)
        prices[g][k][w].init(k,w,g);
    int highest=s.goal;
    for(s.T=start;s.T<=end;s.T+=s.w){
        highest=max(highest,s.verify());
        if((s.T-start)%20==0)cout<<"checked through "<<s.T<<", ceiling "<<highest<<endl;
    }
    cout<<(highest>s.goal?"FAIL":"PASS")<<" d "<<s.d<<" step "<<s.w<<" panels "<<start<<" "<<end
        <<" upper "<<highest<<" / "<<S<<endl;
    return highest>s.goal;
}
