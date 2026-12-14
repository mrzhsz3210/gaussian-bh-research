// Projection on the side of a moving interface and the minimum term.
struct Reduced {
    static constexpr int h=120;
    int mass[h],top[h+2],strip[N][h+2],psi[2][41][641];
    struct Face {
        int loss,lo[h],hi[h];
    };
    int cut[G+1]={-10000,0,4,9,16,24,32,44,60,80,96,10000};
    int floor20(int n){return n<0?-((-n+19)/20):n/20;}
    int val(int r,int z,int l,int u){
        if(l< -320||u>320)return 0;
        auto& f=psi[r][z];
        auto& g=psi[r][z+1];
        return min({f[320+l],f[320+u],g[320+l],g[320+u]});
    }
    void face(Face& a,int i,int x,int y,int p,int q,int z,int other){
        // x,y endpoints along the line as viewed from this alternative
        // p,q endpoints along the line as viewed from the other alternative
        int d=min(120,max({0,p,-q}));
        int64_t sum=0;
        int hi=lut.layer[min(other,120)];
        int gain=0;
        for(int k=0;k<=h;k++){
            int cap=min({hi,strip[d][k+1],int((1LL*lut.layer[2*z]*top[k+1]+S-1)/S)});
            gain=max(gain,cap-int(sum/S));
            if(k>=h)continue;
            int r=k-60;
            int l=min(-x*(x+2*r),-y*(y+2*r));
            l=min({l,-x*(x+2*r+2),-y*(y+2*r+2)});
            int m=clamp(-r,x,y),n=clamp(-r-1,x,y);
            int u=max(-m*(m+2*r),-n*(n+2*r+2));
            a.lo[k]=cut[i]+floor20(l);
            a.hi[k]=cut[i+1]-floor20(-u);
            sum+=1LL*mass[k]*val(0,z,a.lo[k],a.hi[k]);
        }
        a.loss=gain;
    }
    int lv[643],record[40][10][642],curve[40][642];
    int peak(const Face&a,const Face&b,int z){
        int64_t s=1000000000000LL;
        for(int i=0;i<h;i++){
            int j=h-1-i;
            int lo=max(a.lo[i],b.lo[j]),hi=max(a.hi[i],b.hi[j]);
            int l=clamp(lo+321,0,641),u=clamp(hi+320,l,641);
            int k=lv[u-l+1];
            int v=max(record[z][k][l],record[z][k][u+1-(1<<k)]);
            s-=1LL*mass[i]*(S-v);
        }
        return (s+S-1)/S;
    }
    int both(const Face&a,const Face&b,int z){
        int64_t s=0;
        for(int i=0;i<h;i++){
            int j=h-1-i;
            s+=1LL*mass[i]*val(1,z,min(a.lo[i],b.lo[j]),min(a.hi[i],b.hi[j]));
        }
        return s/S;
    }
    struct Item {int loss[2][G];int low[G][G],high[G][G];};
    vector<Item> saved;
    void tables(const vector<Cell>& cells,int T){
        saved.resize(cells.size());
        for(size_t i=0;i<cells.size();i++){
            const auto& c=cells[i];
            if(c.side)continue;
            Item& h=saved[i];
            int x=c.x,y=x+2,p=T-y,q=T+2-x,z=c.z/2-1;
            Face L[G],R[G];
            for(int j=0;j<G;j++){
                face(L[j],j,x,y,p,q,z,c.j);face(R[j],j,p,q,x,y,z,c.i);
                h.loss[0][j]=L[j].loss;h.loss[1][j]=R[j].loss;
            }
            for(int j=0;j<G;j++)for(int k=0;k<G;k++)
                {
                h.low[j][k]=both(L[j],R[k],z);
                h.high[j][k]=peak(L[j],R[k],z);
            }
        }
    }
    void load(){
        ifstream q("peak.bin",ios::binary);
        q.read(reinterpret_cast<char*>(curve),sizeof(curve));
        assert(q&&q.peek()==EOF);
        for(int i=2;i<=642;i++)lv[i]=lv[i/2]+1;
        for(int z=0;z<40;z++){
            for(int t=0;t<642;t++)record[z][0][t]=curve[z][t];
            for(int k=1;k<10;k++)for(int t=0;t+(1<<k)<=642;t++)
                record[z][k][t]=max(record[z][k-1][t],record[z][k-1][t+(1<<(k-1))]);
        }
        ifstream f("capcurve.bin",ios::binary);
        f.read(reinterpret_cast<char*>(mass),sizeof(mass));
        f.read(reinterpret_cast<char*>(top),sizeof(top));
        f.read(reinterpret_cast<char*>(strip),sizeof(strip));
        f.read(reinterpret_cast<char*>(psi),sizeof(psi));
        assert(f&&f.peek()==EOF);
    }
} held;

