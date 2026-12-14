"""Build a labelled-price variant of the verified symmetric kernel."""
from pathlib import Path
src=Path('../price/verify.cpp').read_text(encoding='utf-8-sig')
for old,new in [
        ('// Trivariate Gaussian bounds for arbitrary symmetric scores supplied by ../one/prices.txt.', '// The tagged edge is e, with endpoints e and (e+1)%3.'),
        ('int nrows,price', 'int mode,e,nrows,price'),
        ('''    if(i>j)swap(i,j);
    if(j>k)swap(j,k);
    if(i>j)swap(i,j);
    return price[which][i][j][k];''',
         '''    int v[3]={i,j,k};
    int u=v[e],w=v[(e+1)%3];
    return price[which][min(u,w)][max(u,w)][v[(e+2)%3]];'''),
        ('ifstream f("../one/prices.txt");','ifstream f(mode ? "second.txt" : "first.txt");'),
        ('for(int k=j;k<=6;++k)','for(int k=1;k<=6;++k)'),
        ('for(int a=8;a<32;++a)', 'for(int a=0;a<32;++a)'),
        ('if(c<=a+b+1 && a+b+c<=63)candidates.push_back({a,b,c});','''if(c<=a+b+1 && a+b+c<=63){
            int indices[3]={a,b,c};
            if(mode ? (a>=3 && indices[e]>=5) : (a<2 && b>=3 && c>=5)) candidates.push_back({a,b,c});
        }'''),
        ('n<=2048','n<=8192'),
        ('int main() {','''int main() {
    cin>>mode>>e;
    assert(cin && (mode==0 || mode==1) && e>=0 && e<3 && (mode || e==0));'''),
        ('ifstream f("inputs.bin",ios::binary);','ifstream f("../price/inputs.bin",ios::binary);')]:
    assert src.count(old)==1,old
    src=src.replace(old,new)
Path('verify.cpp').write_text(src,encoding='utf-8')

