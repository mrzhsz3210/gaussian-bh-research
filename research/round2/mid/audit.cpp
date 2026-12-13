// Export sample intervals from exactly the production code, with a separate main.
#define main run_sweep
#include "../sweep.cpp"
#undef main

int main(){
    ifstream file("kernel.dat",ios::binary);
    load(file,sn);load(file,om);load(file,xp);load(file,normal);
    differences();
    ifstream f("levels.dat",ios::binary);
    cout<<setprecision(17);
    for(int i=1;i<=121;i++){
        double v[10];load(f,v);
        if(i!=1&&i!=12&&i!=55&&i!=121)continue;
        r=v[0];l=v[1];copy_n(v+2,4,z);copy_n(v+6,2,w);copy_n(v+8,2,zl);
        prepare();
        for(auto p:vector<Cell>{{1,5,6},{5,11,16},{9,10,13},{11,12,9},
                                {3,6,7},{6,9,10},{8,8,8},{9,10,11}}){
            auto [a,b,c]=p;
            Sweep sweep(a*A/16,b*A/16,min(a+b,32-a-b)*A/16);
            sweep.move(c*A/16,A/1024);
            cout<<i<<" "<<a<<" "<<b<<" "<<c;
            for(auto t:sweep.T)cout<<" "<<t.lo<<" "<<t.hi;
            for(int f=0;f<NF;f++)cout<<" "<<sweep.upper(f);
            cout<<endl;
        }
    }
}
