constexpr int R=16;
struct Bonus{
    int ext[R][N],rates[2*R][G][N];
    struct Price {
        int a[R],b[R];
    } row[G][N][8]{};
    void load(){
        ifstream u("surplus.bin",ios::binary);
        u.read(reinterpret_cast<char*>(&ext),sizeof(ext));
        u.read(reinterpret_cast<char*>(&rates),sizeof(rates));assert(u&&u.peek()==EOF);
        for(int i=0;i<G;i++)for(int j=0;j<N;j++)for(int k=0;k<8;k++){
            Price& p=row[i][j][k];
            for(int r=0;r<R;r++){
                for(int t=j;t<=min(j+k,N-1);t++){
                    p.a[r]=max(p.a[r],rates[2*r][i][t]);
                    p.b[r]=max(p.b[r],rates[2*r+1][i][t]);
                }
                p.b[r]+=ext[r][j];
            }
        }
    }
    int get(int a,int b, const Cell& u){
        const Price& p=row[a/2][u.i][u.h];
        const Price& q=row[b/2][u.j][u.k];
        int v=2000000;
        for(int r=0;r<R;r++)v=min({v,p.a[r]+q.b[r],q.a[r]+p.b[r]});
        return v;
    }
} more;
