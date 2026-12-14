"""Specialize the previous interval kernels for four true nulls and two alternatives."""
from pathlib import Path
from subprocess import run
import sys

root = Path(__file__).resolve().parents[2] / 'night' / 'finite6'
sys.path[:0] = [str(root / 'wide'), str(root)]
import refine
from local import localized
from build import flags

def replace(src, before, after):
    if src.count(before) != 1:
        raise ValueError(before)
    return src.replace(before, after)

def truth_source():
    src = refine.source()
    src = replace(src, 'I transfer[F][33],goal[F];', 'I transfer[F][33],goal[F],reverse_cost[F][6][6];')
    src = replace(src, 'f>>goal[t];', '''for(auto &row: reverse_cost[t])for(I &x:row){f>>x; assert(abs(x)<=2000000);}
        f>>goal[t];''')
    src = replace(src, 'offset[f]=toll[f]-tick(mid);', '''offset[f]=toll[f]-tick(mid);
            if(start>=A/2){
                I worst=0;
                for(int z=start;z<end;z++){
                    I value=0;
                    for(int j=0;j<6;j++)for(int k=0;k<6;k++){
                        I cost=reverse_cost[f][j][k];
                        if(cost)value+=cost*d.pair(j*6+k,cost>0?z:z+1)+abs(cost)*E;
                    }
                    worst=max(worst,value);
                }
                toll[f]-=3*worst;
            }''')
    src = src.replace('300000','1500000')
    src = replace(src, 'if(next.empty()){', '''if(next.size()>600000){cout<<"too many boxes"<<endl;return false;}
        if(next.empty()){''')
    return src

def gate_source():
    src = localized()
    src = src.replace('150000','2000000').replace('500000','3000000')
    src = src.replace('n==4096','n==8192').replace('n<=4096','n<=8192')
    src = replace(src, 'I transfer[33],adj[33],K,target;', 'I transfer[33],adj[33],K,target,shift[6],nu;')
    src = replace(src, 'in>>K>>target;', '''for(I &v:shift){in>>v;assert(abs(v)<=2000000);}
        in>>nu; assert(0<=nu&&nu<=2000000);
        in>>K>>target;''')
    src = replace(src,'+4*(a*b*(z-x*y))','+3*(a*b*(z-x*y))')
    src = replace(src,'+8*(pos(x)*y2*z)-12*(x2*y2*pos(y))','+6*(pos(x)*y2*z)-9*(x2*y2*pos(y))')
    src = replace(src,'auto rate=4*','auto rate=3*')
    src = replace(src, 'for(int i=0;i<6;i++)if(q.up[i]||q.down[i]){',
        '''for(int i=0;i<6;i++)if(q.up[i]||q.down[i]||q.shift[i]){
        I shift=e.start>=A/2?q.shift[i]:0;''')
    src = replace(src,'I a=S*q.anch[i],b=a,m=a;', 'I a=S*(q.anch[i]+shift),b=a,m=a;')
    src = replace(src,'a=max(a,-S*q.down[i]);b=min(b,S*q.up[i]);',
        'a=max(a,S*(shift-q.down[i]));b=min(b,S*(shift+q.up[i]));')
    src = replace(src,'min(q.down[i],(max(I(0),-m)+S-1)/S)', 'min(max(I(0),q.down[i]-shift),(max(I(0),-m)+S-1)/S)')
    src = replace(src,'score=q.S[6][6]*level+abs(q.S[6][6]);',
        '''score=q.S[6][6]*level+abs(q.S[6][6])+(q.nu*min(node.pos,24000)*P+999)/1000;
        for(int edge:{x,y})if(edge>=A/2)for(int i=0;i<6;i++)
            score+=q.shift[i]*gate.C[i][edge]+E2*abs(q.shift[i]);''')
    src = replace(src,'node.pos==10 || node.pos==119990','node.pos==4 || node.pos==119996')
    src = replace(src,'''for(auto &row:current->S)for(I v:row)amount=max(amount,abs(v));
            node.extra=(amount*P+99)/100;''', '''I tail[7]={},sign=node.pos==4?-1:1;
            for(int j=5;j>=0;--j)tail[j]=tail[j+1]+current->shift[j];
            for(int i=0;i<=6;i++)for(int j=0;j<=6;j++){
                I cost=sign*current->S[i][j]+max(I(0),sign*tail[i])+max(I(0),sign*tail[j]);
                amount=max(amount,cost);
            }
            node.extra=(amount*P+249)/250;''')
    return twoway(src)

def twoway(s):
    """Start at the nearer singular endpoint, adapted from n5/_scratch/sweep2.py."""
    s=replace(s,'Sweep(int x,int y,int end):', 'Sweep(int x,int y,int end,bool up):')
    s=replace(s,'pos(end),q(*current)', 'pos(up?y-x:end),q(*current)')
    s=replace(s,'                I coeff=q.D[i][j];\n                I start=sign', '''                if(up){
                    a=gate.C[i][x]+data0.pair(6*i+j,y-x)-P*(i+1);
                    b=gate.C[j][y];
                    sign=sine[y]*z[i]-sine[y-x]*gate.z-sine[x]*z[j];
                }
                I coeff=q.D[i][j];
                I start=sign''')
    s=replace(s,'''        while(pos>to) {
            int prev=pos;pos-=stride;
            I a=cosine(prev),b=cosine(pos),m=(a+b)/2,w=(b-a)/2;''',
        '''        const int direction=pos>to?1:-1;
        assert(abs(to-pos)%stride==0);
        while(pos!=to){
            int prev=pos;pos-=direction*stride;
            int left=min(prev,pos),right=max(prev,pos);
            I a=cosine(right),b=cosine(left),m=(a+b)/2,w=(b-a)/2;''')
    s=replace(s,'I mass=data0.pair(i*6+j,pos)-data0.pair(i*6+j,prev);',
         'I mass=data0.pair(i*6+j,left)-data0.pair(i*6+j,right);')
    s=replace(s,'I coeff=q.D[i][j];\n                I added=', 'I coeff=direction*q.D[i][j];\n                I added=')
    s=replace(s,'''            Sweep row(x[a].mid,x[b].mid,limit*step);
            vector<Box> pending;
            for(int p=ends[h];p<ends[h+1];p++){
                int c=cells[p].c;''',
        '''            vector<Box> pending;
            int cut=ends[h];
            while(cut<ends[h+1]&&(node.pos==5000||node.pos==2400||2*cells[cut].c+1>=(b-a)+limit))cut++;
            for(bool up:{false,true}){
                int l=up?cut:ends[h],r=up?ends[h+1]:cut;
                if(l==r)continue;
                Sweep row(x[a].mid,x[b].mid,limit*step,up);
                for(int k0=l;k0<r;k0++){
                int p=up?r-1-(k0-l):k0;
                int c=cells[p].c;''')
    s=replace(s,'                row.move(center,max(1,min(A/512,step/16)));', '''                assert(up?row.pos<=center:row.pos>=center);
                row.move(center,max(1,min(A/512,step/16)));''')
    s=replace(s,'            if(!pending.empty()){','            }\n            if(!pending.empty()){')
    return s

def build(work,part):
    src = truth_source() if part=='triple' else gate_source()
    if part=='gate':
        src=replace(src,'node.pos==5000||node.pos==2400||',
                    'node.pos==5000||node.pos==2400||node.pos==119996||')
    run(flags+['-x','c++','-','-o',str(work/(part+'.exe'))],input=src.encode(),check=True)

