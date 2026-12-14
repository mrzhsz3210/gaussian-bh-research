// Sweeping angular boxes for symmetric trivariate CDF prices.
I z[D],mass1[D],C[H][A+1],weight[H][A][2],price[D+1][D+1][D+1],goal;
int pairkey(int i,int j){
    if(i>j)swap(i,j);
    return D*i-i*(i+1)/2+j;
}
struct Term {int k;I w;};
struct Mix {
    int i,j,p;
    I two,minimum,maximum;
    vector<Term> triples;
};
vector<Mix> terms;
I offset;
void load(){
    ifstream f("inputs.bin",ios::binary);
    auto read=[&](auto& x){f.read(reinterpret_cast<char *>(&x),sizeof(x));assert(f);};
    read(sine);read(cdf);read(z);read(mass1);read(C);read(weight);read(price);read(goal);
    assert(f.peek()==EOF&&cdf[8*L]==P);
    offset=P*price[D][D][D];
    for(int i=0;i<D;i++){
        I c=price[i][D][D];
        offset+=3*(c*mass1[i]+abs(c));
        for(int j=0;j<D;j++){
            Mix m{i,j,pairkey(i,j),price[i][j][D],0,0,{}};
            for(int k=0;k<D;k++){
                I u=price[i][j][k];
                if(u)m.triples.push_back({k,u});
            }
            I suffix=m.two;
            m.minimum=m.maximum=suffix;
            for(auto it=m.triples.rbegin();it!=m.triples.rend();++it){
                suffix+=it->w;
                m.minimum=min(m.minimum,suffix);m.maximum=max(m.maximum,suffix);
            }
            if(m.two||!m.triples.empty())terms.push_back(m);
        }
    }
}
struct Edge {
    int l,r,mid;
    Interval cosrange;
    I w[H][2],pairscore;
    Edge(int a,int step):l(a*step),r(l+step),mid(l+step/2),cosrange{cosine(r)-1,cosine(l)+1}{
        for(int p=0;p<H;p++){
            w[p][0]=65536;w[p][1]=0;
            for(int t=l;t<r;t++){
                w[p][0]=min(w[p][0],weight[p][t][0]);
                w[p][1]=max(w[p][1],weight[p][t][1]);
            }
        }
        pairscore=score(mid);
    }
    I score(int where) const{
        I u=0;
        for(auto &m:terms)if(m.two)u+=m.two*C[m.p][where]+E*abs(m.two);
        return u;
    }
    I variation(const Edge& b,const Edge& c,int center) const{
        Conditional cond(cosrange,b.cosrange,c.cosrange);
        I lower=0,upper=0;
        constexpr I S=Conditional::S;
        for(auto &m:terms){
            I low=S*m.two,high=low;
            for(auto e:m.triples){
                auto v=cond.range(z[m.i],z[m.j],z[e.k]);
                I bot=cond.norm.lower(v.lo)/(P/S);
                I top=S-cond.norm.lower(-v.hi)/(P/S);
                low+=e.w*(e.w>0?bot:top);high+=e.w*(e.w>0?top:bot);
            }
            low=max(low,S*m.minimum);high=min(high,S*m.maximum);
            assert(low<=high);
            lower+=low*w[m.p][low<0];upper+=high*w[m.p][high>0];
        }
        auto take=[](I u,int len){
            if(u<=0||!len)return I(0);
            assert(A%len==0);
            return (u-1)/(A/len)+1;
        };
        return max(take(upper,center-l),take(-lower,r-center));
    }
};
struct Row {
    I u,v,base,top,total;
    int pos;
    Row(const Edge&a,const Edge&b,int end):
        u(cosine(a.mid)),v(cosine(b.mid)),base(cosine(end)),top(cosine(b.mid-a.mid)),
        total(offset+a.pairscore+b.pairscore),pos(end){
        int x=a.mid,y=b.mid;
        for(auto&m:terms){
            int i=m.i,k=m.j;
            I h=sine[y]*z[i]+sine[x]*z[k];
            for(auto e:m.triples){
                int j=e.k;
                I c=e.w;
                I left=C[pairkey(i,j)][x]+C[pairkey(j,k)][y]-mass1[j];
                I right=C[m.p][end];
                I sign=sine[end]*z[j]+(x+y>A?h:-h);
                if(x+y>A){right+=left+P-mass1[i]-mass1[k]; left=0;}
                I start=sign>16*Q?right:sign< -16*Q?left:(c>0?max(left,right):min(left,right));
                total+=c*start+(4*E+16)*abs(c);
            }
        }
    }
    void move(int end,int stride){
        while(pos>end){
            int old=pos;pos-=stride;
            I a=cosine(old),b=cosine(pos),m=(a+b)/2,w=(b-a)/2;
            Normal phi(a,b,base,top);
            for(auto &g:terms)if(!g.triples.empty()){
                I mass=C[g.p][pos]-C[g.p][old];
                if(!mass)continue;
                I x=z[g.i],y=z[g.j];
                I lambda=v*x+u*y;
                I eta=(u-v*m/Q)*x+(v-u*m/Q)*y;
                for(auto e:g.triples){
                    I t=z[e.k];
                    I mid=((Q-m*m/Q)*t-eta)/Q;
                    I rad=w*((abs(lambda-2*m*t)+w*abs(t))/Q)/Q+256;
                    I value=e.w>0?(mass*(P-phi.lower(-mid-rad))+P-1)/P:mass*phi.lower(mid-rad)/P;
                    total+=e.w*value;
                }
            }
        }
        assert(pos==end);
    }
};
I peak=INT64_MIN;
bool success(const Row&row,const Edge&a,const Edge&b,const Edge&c){
    I main=row.total+(row.pos==c.mid?c.pairscore:c.score(row.pos));
    I score=main+a.variation(b,c,a.mid)+b.variation(c,a,b.mid)+c.variation(a,b,row.pos);
    if(score>=goal)return false;
    #pragma omp critical
    peak=max(peak,score);
    return true;
}
int main(){
    load();
    vector<Box> pending;
    for(int a=0;a<32;a++)for(int b=a;b<32;b++)for(int c=b;c<32;c++)
        if(c<=a+b+1&&a+b+c<64)pending.push_back({a,b,c});
    I count=0;
    for(int n=32;n<A;n*=2){
        count+=pending.size();
        int step=A/n;
        vector<Edge> edges;
        for(int i=0;i<n;i++)edges.emplace_back(i,step);
        sort(pending.begin(),pending.end(),[](Box a,Box b){
            if(a.a!=b.a)return a.a<b.a;
            if(a.b!=b.b)return a.b<b.b;
            return a.c>b.c;
        });
        vector<int> ends{0};
        for(int i=1;i<int(pending.size());i++)
            if(pending[i-1].a!=pending[i].a||pending[i-1].b!=pending[i].b)ends.push_back(i);
        ends.push_back(int(pending.size()));
        vector<Box> next;
        #pragma omp parallel for schedule(dynamic)
        for(int g=0;g<int(ends.size())-1;g++){
            int i=pending[ends[g]].a,j=pending[ends[g]].b;
            int last=min(i+j+1,2*n-i-j-1);
            Row row(edges[i],edges[j],last*step);
            vector<Box> extra;
            for(int t=ends[g];t<ends[g+1];t++){
                int k=pending[t].c;
                row.move(k*step+(k==last?0:step/2),max(1,step/16));
                if(success(row,edges[i],edges[j],edges[k]))continue;
                for(int u:{2*i,2*i+1})for(int v:{2*j,2*j+1})for(int w:{2*k,2*k+1})
                    if(u<=v&&v<=w&&w<=u+v+1&&u+v+w<4*n)extra.push_back({u,v,w});
            }
            if(!extra.empty()){
                #pragma omp critical
                next.insert(next.end(),extra.begin(),extra.end());
            }
        }
        cout<<"grid "<<n<<" tested "<<pending.size()<<" pending "<<next.size()<<endl;
        if(next.empty()){
            cout<<"PASS boxes "<<count<<" upper "<<peak<<" target "<<goal<<endl;
            return 0;
        }
        if(next.size()>350000) return 1;
        pending.swap(next);
    }
    return 1;
}


