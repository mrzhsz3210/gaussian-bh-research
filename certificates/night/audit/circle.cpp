// Independent check without interval splitting. Units in d are half sectors.
#include <algorithm>
#include <cassert>
#include <iostream>
using namespace std;
int tests=0, a[7]={};
bool fits(){
    for(int k=0;k<24;k++){
        int d[7];
        for(int i=0;i<7;i++){
            int v=abs(2*a[i]+(i!=0)-2*k);
            d[i]=min(v,48-v)+(i!=0);
        }
        sort(d,d+7);
        if(d[0]<=6 && d[1]<=8 && d[2]<=12 && d[3]<=14 && d[0]+d[4]<=24)
            return true;
    }
    return false;
}
void visit(int i){
    if(i==7){
        tests++;
        assert(fits());
        return;
    }
    for(a[i]=a[i-1];a[i]<24;a[i]++)visit(i+1);
}
int main(){
#ifdef NDEBUG
#error Assertions required
#endif
    visit(1);
    assert(tests==475020);
    cout<<"PASS "<<tests<<" ordered sectors, independent direct test"<<endl;
}
