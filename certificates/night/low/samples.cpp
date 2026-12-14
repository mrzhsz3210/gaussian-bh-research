// Compare the angular path at non-nodal values against an independent integral.
#include "copula.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) {
    assert(argc==2);
    init();
    Table tab;
    tab.load(argv[1]);
    assert(tab.n==64&&tab.f==2);
    Curve a;
    int count=0;
    for(int j:{0,1,30,64,121,167,208,271,303,320}){
        const auto& z=tab.z[j];
        for(int i:{1,2,5})for(int t:{250000,10000000,20250000,50000000,150000000,500000000}){
            int m=lower_bound(tab.knots.begin(),tab.knots.end(),t)-tab.knots.begin();
            assert(tab.knots.at(m)==t);
            a.make(min<double>(i,t/double(P)),z.lambda,z.coeff[m][i-1]);
            for(int r:{-4,-1,1,2,4}){
                int w=(28+r)*N+(count*83+3)%N,k=w*Q+(count*49+713)%Q;
                cout<<j<<' '<<i<<' '<<t<<' '<<k<<' '<<setprecision(17)<<a.at(k)<<' '
                    <<a.bound(k,t,false)<<' '<<a.bound(k,t,true)<<'\n';
                count++;
            }
        }
    }
}
