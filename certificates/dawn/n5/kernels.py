"""Construct the oriented trivariate verification kernels from the finite6 implementation."""
from pathlib import Path
from subprocess import run
import sys

root=Path(__file__).resolve().parents[2]/'night'/'finite6'
sys.path[:0]=[str(root/'wide'),str(root)]
from refine import source
from local import localized
from build import flags

def apply(src,patches):
    for a,b in patches:
        if src.count(a)!=1:
            raise ValueError(a)
        src=src.replace(a,b)
    return src

def triple():
    s=source()
    a=s.index('I transfer[F]')
    b=s.index('void init()')
    s=s[:a]+'''I transfer[F][2][33],goal[F];
int low,high,base0,end0,mode,slot;
int score(int which,int i,int j,int k) {
    if(max({i,j,k})>7) return 0;
    return slot==0?price[which][i][j][k]:slot==1?price[which][j][k][i]:price[which][k][i][j];
}
void load(){
    ifstream f("triple.txt");
    f>>low>>high>>base0>>end0>>mode>>slot;assert(f&&0<=slot&&slot<=2&&(!slot||mode==1));
    assert(f&&0<=low&&low<high&&high<=32&&0<=base0&&base0<end0&&end0<=32&&0<=mode&&mode<=4);
    nrows=1;
    for(int i=1;i<=7;++i)for(int j=1;j<=7;++j)for(int k=1;k<=7;++k){
        int &v=price[0][i][j][k];
        f>>v;
        assert(f&&abs(v)<=150000);
    }
    for(auto &r:transfer[0])for(I &x:r){f>>x;assert(f&&abs(x)<=300000);}
    f>>goal[0];assert(f&&abs(goal[0])<=1000000&&price[0][7][7][7]==0);
    f>>ws;assert(f.eof());
}
''' +s[b:]
    s=s.replace('transfer[f][','transfer[f][marked][')
    return apply(s,[
        ('F=16','F=1'),
        ('int start,int step,bool endpoint)', 'int start,int step,bool endpoint,bool marked)'),
        ('top(cosine(y-x))','top(cosine(abs(y-x)))'),
        ('if(!endpoint) dn+=','if(mid>start) dn+='),
        ('up+=changes','if(mid<end)up+=changes'),
        ('3*side[f][j]','side[f][j]'),
        ('3*a.side[x][f]','a.side[x][f]'),
        ('3*row.score_upper(f)','row.score_upper(f)'),
        ('3*(a.side[0][f]+b.side[1][f]+c.side[2][f])','a.side[0][f]+b.side[1][f]+c.side[2][f]'),
        ('quick[f]>=3*P*goal[f]','quick[f]>=P*goal[f]'),
        ('quick[f])>=3*P*goal[f]','quick[f])>=P*goal[f]'),
        ('" target "<<3*P*goal[f]','" target "<<P*goal[f]'),
        ('" rows denominator "<<3*P','" rows denominator "<<P'),
        ('''for(int a=cutoff;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)
        if(c<=a+b+1 && a+b+c<=63)candidates.push_back({a,b,c});''',
        '''for(int a=0;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c){
        int v[]={a,b,c};
        auto inside=[&](int i){return (i==slot?base0:low)<=v[i]&&v[i]<(i==slot?end0:high);};
        if(!(inside(0)&&inside(1)&&inside(2)))continue;
        if(mode==3&&c>=4&&(b>=4||a>=2))continue;
        if(mode==4&&b>=2)continue;
        if(c+1>=abs(b-a)&&c<=a+b+1&&a+b+c<=63)candidates.push_back({a,b,c});
    }
    assert(!candidates.empty());'''),
        ('vector<Edge> middle,endpoint;', 'vector<Edge> middle,other,lower;'),
        ('middle.emplace_back(d,i*step,step,false); endpoint.emplace_back(d,i*step,step,true);',
         '''middle.emplace_back(d,i*step,step,0,false);other.emplace_back(d,i*step,step,0,true);
            lower.emplace_back(d,i*step,step,true,slot==2);'''),
        ('''bool edge=c==limit;
                s.move(c*step+(edge?0:step/2),max(1,min(A/1024,step/32)));
                if(pass(s,middle[a],middle[b],edge?endpoint[c]:middle[c])) continue;''',
        '''int center=clamp(c*step+step/2,abs(b-a)*step,limit*step);
                assert(c*step<=center&&center<=(c+1)*step);
                const Edge &chosen=center==c*step?lower[c]:slot==2?other[c]:middle[c];
                s.move(center,max(1,min(A/1024,step/8)));
                if(pass(s,slot==0?other[a]:middle[a],slot==1?other[b]:middle[b],chosen)) continue;'''),
        ('        candidates.swap(next);','        if(next.size()>1800000){cout<<"FAIL count "<<next.size()<<endl;return false;}\n        candidates.swap(next);')
    ])

def gate():
    s=localized()
    s=apply(s,[
        ('int cutoff,number;','int cutoff,number,top;'),
        ('I transfer[33],adj[33],K,target;', 'I transfer[33],adj[33],other[33],K,target;'),
        ('for(int i=0;i<7;i++)for(int j=i;j<7;j++){','for(int i=0;i<7;i++)for(int j=0;j<7;j++){'),
        ('            S[j][i]=S[i][j];',''),
        ('        in>>K>>target;', '        for(I &v:other){in>>v;assert(abs(v)<=150000);}\n        in>>K>>target;'),
        ('''        for(int i=0;i<6;i++){
            anch[i]''','''        init();
    }
    void transpose(){
        for(int i=0;i<7;i++)for(int j=0;j<i;j++)swap(S[i][j],S[j][i]);
        for(int i=0;i<=32;i++)swap(adj[i],other[i]);
        init();
    }
    void init(){
        for(int i=0;i<6;i++){
            anch[i]'''),
        ('const Score *current;','const Score *current,*transposed;'),
        ('I gate_variation(const Edge& e,const Edge& other,const Edge& t){\n    auto &q=*current;',
         'I gate_variation(const Edge& e,const Edge& other,const Edge& t,const Score& q){'),
        ('I offset=16*P', 'I offset=32*P'),
        ('score+=q.anch[i]*(gate.C[i][x]+gate.C[i][y])+2*E2*abs(q.anch[i]);',
         '''score+=q.anch[i]*gate.C[i][x]+transposed->anch[i]*gate.C[i][y]
                   +E2*(abs(q.anch[i])+abs(transposed->anch[i]));'''),
        ('(q.aval(x.mid)+q.aval(y.mid))/2','q.aval(x.mid)+transposed->aval(y.mid)'),
        ('gate_variation(x,y,t)+gate_variation(y,x,t)','gate_variation(x,y,t,q)+gate_variation(y,x,t,*transposed)'),
        ('int k=cutoff;k<32;k++','int k=cutoff;k<top;k++'),
        ('prices>>number>>cutoff;', 'prices>>number>>cutoff>>top;assert(cutoff<top&&top<=32);'),
        ('        current=&scores[node.key-1];','''        const auto& original=scores[node.key-1];
        Score reversed=original;
        reversed.transpose();
        current=&original;
        transposed=&reversed;'''),
        ('        failed+=!verify();','''        failed+=!verify();
        bool need=false;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)need|=original.S[i][j]!=reversed.S[i][j];
        for(int i=0;i<=32;i++)need|=original.adj[i]!=reversed.adj[i];
        if(need){swap(current,transposed);failed+=!verify();}'''),
        ('n<=4096','n<=8192'),('n==4096','n==8192'),
    ])
    return twoway(s)

def twoway(s):
    s=apply(s,[
        ('Sweep(int x,int y,int end):', 'Sweep(int x,int y,int end,bool up):'),
        ('pos(end),q(*current)', 'pos(up?y-x:end),q(*current)'),
        ('                I coeff=q.D[i][j];\n                I start=sign', """                if(up){
                    a=gate.C[i][x]+data0.pair(6*i+j,y-x)-P*(i+1);
                    b=gate.C[j][y];
                    sign=sine[y]*z[i]-sine[y-x]*gate.z-sine[x]*z[j];
                }
                I coeff=q.D[i][j];
                I start=sign"""),
        ("""        while(pos>to) {
            int prev=pos;pos-=stride;
            I a=cosine(prev),b=cosine(pos),m=(a+b)/2,w=(b-a)/2;""",
        """        const int direction=pos>to?1:-1;
        assert(abs(to-pos)%stride==0);
        while(pos!=to){
            int prev=pos;pos-=direction*stride;
            int left=min(prev,pos),right=max(prev,pos);
            I a=cosine(right),b=cosine(left),m=(a+b)/2,w=(b-a)/2;"""),
        ('I mass=data0.pair(i*6+j,pos)-data0.pair(i*6+j,prev);',
         'I mass=data0.pair(i*6+j,left)-data0.pair(i*6+j,right);'),
        ('I coeff=q.D[i][j];\n                I added=', 'I coeff=direction*q.D[i][j];\n                I added='),
        ("""            Sweep row(x[a].mid,x[b].mid,limit*step);
            vector<Box> pending;
            for(int p=ends[h];p<ends[h+1];p++){
                int c=cells[p].c;""",
        """            vector<Box> pending;
            int cut=ends[h];
            while(cut<ends[h+1]&&2*cells[cut].c+1>=(b-a)+limit)cut++;
            for(bool up:{false,true}){
                int l=up?cut:ends[h],r=up?ends[h+1]:cut;
                if(l==r)continue;
                Sweep row(x[a].mid,x[b].mid,limit*step,up);
                for(int k0=l;k0<r;k0++){
                int p=up?r-1-(k0-l):k0;
                int c=cells[p].c;"""),
        ('                row.move(center,max(1,min(A/512,step/16)));', '''                assert(up?row.pos<=center:row.pos>=center);
                row.move(center,max(1,min(A/512,step/16)));'''),
        ('            if(!pending.empty()){','            }\n            if(!pending.empty()){'),
    ])
    return s

def compile_kernel(work,name):
    exe=work/(name+'.exe')
    code=triple() if name=='triple' else gate()
    run(flags+['-x','c++','-','-o',str(exe)],input=code.encode(),check=True,cwd=work)
    return exe
