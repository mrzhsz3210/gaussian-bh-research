"""Oriented kernels for the two pairs. Treat the two cross-edges symmetrically."""
from kernel import truth_source,gate_source,replace,flags,run

def oriented_truth():
    s=truth_source()
    a=s.index('I transfer[F]')
    b=s.index('void init()')
    s=s[:a]+'''I transfer[F][2][33],goal[F],reverse_cost[F][2][6][6];
int slot,which;
int score(int f,int i,int j,int k){
    if(max({i,j,k})>7)return 0;
    return slot==0?price[f][i][j][k]:slot==1?price[f][j][k][i]:price[f][k][i][j];
}
void load(){
    ifstream f("triple.txt");
    f>>nrows>>which>>slot;
    assert(f&&1<=nrows&&nrows<=F);
    assert((which==0&&slot==0)||(which==1&&0<=slot&&slot<=2));
    for(int t=0;t<nrows;t++){
        for(int i=1;i<=7;i++)for(int j=1;j<=7;j++)for(int k=1;k<=7;k++){
            int &v=price[t][i][j][k];
            f>>v; assert(f&&abs(v)<=1500000);
        }
        for(auto &p:transfer[t])for(I &x:p){f>>x;assert(f&&abs(x)<=10000000);}
        for(auto &a:reverse_cost[t])for(auto &p:a)for(I &x:p){f>>x;assert(f&&abs(x)<=2000000);}
        f>>goal[t];
        assert(f&&abs(goal[t])<=2000000&&price[t][7][7][7]==0);
    }
    f>>ws;assert(f.eof());
}
'''+s[b:]
    s=s.replace('transfer[f][','transfer[f][mark][').replace('reverse_cost[f][','reverse_cost[f][mark][')
    s=replace(s,'int start,int step,bool endpoint)', 'int start,int step,bool endpoint,bool mark)')
    s=replace(s,'''for(int a=cutoff;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)
        if(c<=a+b+1 && a+b+c<=63)candidates.push_back({a,b,c});''',
        '''for(int a=0;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c){
        int t[]={a,b,c};
        if(which==0&&(a>=4||b<2||c<3))continue;
        if(which==1&&(a<2||t[slot]<4))continue;
        if(c<=a+b+1&&a+b+c<=63)candidates.push_back({a,b,c});
    }''')
    s=replace(s,'vector<Edge> middle,endpoint;', 'vector<Edge> middle,marked,endpoint;')
    s=replace(s,'middle.emplace_back(d,i*step,step,false); endpoint.emplace_back(d,i*step,step,true);',
             '''middle.emplace_back(d,i*step,step,false,false);
            marked.emplace_back(d,i*step,step,false,true);
            endpoint.emplace_back(d,i*step,step,true,slot==2);''')
    s=replace(s,'pass(s,middle[a],middle[b],edge?endpoint[c]:middle[c])',
         'pass(s,slot==0?marked[a]:middle[a],slot==1?marked[b]:middle[b],edge?endpoint[c]:slot==2?marked[c]:middle[c])')
    return s

def oriented_gate():
    s=gate_source()
    s=replace(s,'int cutoff,number;','int cutoff,number,top;')
    s=replace(s,'int k=cutoff;k<32;k++','int k=cutoff;k<top;k++')
    s=replace(s,'prices>>number>>cutoff;', 'prices>>number>>cutoff>>top;assert(cutoff<top&&top<=32);')
    s=replace(s,'int failed=0;', 'I transfer_cost;int failed=0;')
    s=replace(s,'>>node.next>>E2)', '>>node.next>>E2>>transfer_cost)')
    s=replace(s,'node.extra=0;', 'assert(abs(transfer_cost)<=10000000);node.extra=P*transfer_cost;')
    s=replace(s,'node.extra=(amount*P+249)/250;', 'node.extra+=(amount*P+249)/250;')
    return s

def compile_role(folder,part):
    src=oriented_truth() if part=='triple' else oriented_gate()
    run(flags+['-x','c++','-','-o',str(folder/(part+'.exe'))],input=src.encode(),check=True)
