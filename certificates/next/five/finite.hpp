// Integer enclosures for the conditional normal comparisons at finite levels.
constexpr int L=8192;
I zl[5],zh[5],cl[N+1],ch[N+1],normal[12*L+1],low[2*N][25],W[216][64];
void load(ifstream& f){
    for(I *p:{zl,zh})f.read((char*)p,sizeof(zl));
    for(I *p:{cl,ch})f.read((char*)p,sizeof(cl));
    f.read((char*)normal,sizeof(normal));
    f.read((char*)W,sizeof(W));
    f.read((char*)low[N],sizeof(low)/2);
    for(int k=N-1;k>0;k--)for(int i=0;i<25;i++)
        low[k][i]=min(low[k*2][i],low[k*2+1][i]);
}
struct Interval{I lo,hi;};
I down(I x,I y){return x/y-(x%y<0);}
Interval operator*(Interval a,Interval b){
    auto mm=minmax({a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi});
    return {down(mm.first,S),-down(-mm.second,S)};
}
Interval operator+(Interval a,Interval b){return {a.lo+b.lo,a.hi+b.hi};}
Interval operator-(Interval a,Interval b){return {a.lo-b.hi,a.hi-b.lo};}
Interval square(Interval a){
    auto b=a*a;
    return {max<I>(0,b.lo),b.hi};
}
I isqrt(I x){
    I l=0,h=2*S;
    assert(0<x&&x<h*h);
    while(h-l>1){
        I m=(l+h)/2;
        if(m*m<=x)l=m;
        else h=m;
    }
    return l;
}
I cdf(I x,Interval sd){
    I k=down(L*x,x<0?sd.lo:sd.hi);
    return k< -6*L?0:normal[min<I>(12*L,k+6*L)];
}
void improve(const Trip& b,I *base){
    I p[216]={};
    for(int e=0;e<3;e++){
        auto get=[&](int j){return Interval{cl[b[j].h],ch[b[j].l]};};
        int v=(e+1)%3,w=(e+2)%3;
        auto x=get(e),y=get(v),z=get(w);
        Interval d=Interval{S,S}-square(x);
        if(d.lo<S/16)continue;
        auto inv=Interval{S*S/d.hi,S*S/d.lo+1};
        auto a=(z-x*y)*inv,c=(y-x*z)*inv;
        auto r=Interval{S,S}-a*z-c*y;
        if(r.lo<=0||r.lo>S)continue;
        auto sd=Interval{isqrt(r.lo*S),isqrt(min(r.hi,S)*S)+1};
        int idx[3]={};
        for(int i=1;i<5;i++)for(int j=1;j<5;j++){
            idx[e]=i;idx[v]=j;
            I mass=low[b[e].k][5*i+j];
            if(mass<=0)continue;
            auto m=a*Interval{zl[i-1],zh[i]}+c*Interval{zl[j-1],zh[j]};
            for(int k=0;k<6;k++){
                idx[w]=k;
                int t=36*idx[0]+6*idx[1]+idx[2];
                I pr=(k==5?S:cdf(zl[k]-m.hi,sd))+(k?cdf(m.lo-zh[k-1],sd):S)-S;
                p[t]=max(p[t],pr*mass/S);
            }
        }
    }
    for(int i=0;i<216;i++)if(p[i])
        for(int j=0;j<64;j++)base[j]-=p[i]*W[i][j];
}
