from pathlib import Path
from subprocess import run

def source():
    path=Path(__file__).resolve().parent.parent/'gate.cpp'
    src=path.read_text(encoding='utf-8-sig')
    for old,new in [
        ('I transfer[33],K,target;', 'I transfer[33],adj[33],K,target;'),
        ('    void load(ifstream &in) {','''    I aval(int t)const{
        int unit=A/32,i=min(t/unit,31);
        return adj[i]*P+(adj[i+1]-adj[i])*(t-i*unit)*(P/unit);
    }
    void load(ifstream &in) {'''),
        ('        in>>K>>target;', '''        for(I &v:adj){in>>v;assert(abs(v)<=150000);}
        in>>K>>target;'''),
        ('    I low=slope.lo*q.K*(P/Q),high=slope.hi*q.K*(P/Q);','''    int key=e.start/(A/32);
    I offset=16*P*(q.adj[key]-q.adj[key+1]);
    I low=offset+slope.lo*q.K*(P/Q),high=offset+slope.hi*q.K*(P/Q);'''),
        ('row.score+q.tval(row.pos)+','row.score+q.tval(row.pos)+(q.aval(x.mid)+q.aval(y.mid))/2+'),
    ]:
        if src.count(old)!=1:raise ValueError(old)
        src=src.replace(old,new)
    src=src[:src.index("struct Conditional")]+(path.parent/"wide/tight.hpp").read_text(encoding="utf-8-sig")+'\n'+src[src.index("I gate_variation"):]
    src=src[:src.index("    Interval zrest[6];")]+src[src.index("    for(int i=0;i<6;i++)if(q.up"):]
    src=src.replace("        auto mean=cond.u*point(data0.z[i])+second;", "")
    src=src.replace("auto r=zrest[j]-mean;", "auto r=cond.range(data0.z[i],gate.z,data0.z[j]);")
    src=src[:src.index("    Interval xi[6],yj[6];")]+"    constexpr I S=Conditional::S;\n"+src[src.index("    for(int i=0;i<6;i++)for(int j=0;j<6;j++)if(q.D[i][j])"):]
    src=src.replace("auto r=rest-xi[i]-yj[j];","auto r=cond.range(data0.z[i],data0.z[j],gate.z);")
    src=src.replace("constexpr I E2=65536;", "I E2;").replace(">>node.next){",">>node.next>>E2){assert(4<=E2&&E2<=65536);")
    src=src.replace("n<=2048", "n<=4096").replace("n==2048","n==4096").replace("next.size()>300000","next.size()>450000")
    return src

flags=['g++','-O3','-std=c++17','-fopenmp','-Wall','-Wextra','-fsanitize=signed-integer-overflow','-fsanitize-undefined-trap-on-error']
