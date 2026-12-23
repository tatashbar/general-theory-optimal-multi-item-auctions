#include <algorithm>
#include <vector>
#include <cstdint>

using I = std::int64_t;
// Charge column y-suffix increments as opportunity costs of bidder 1's region.
// The state is the left boundary h of the currently processed row.
extern "C" I path(int n,int k,int left,int bottom,const I *field) {
    int m=n*k;
    std::vector<I> previous(m+1,0), full(m,0), opt(m,0);
    for(int y=m-1;y>=0;y--) {
        I row=0, rent=0, loss=0, continuation=0;
        for(int i=n-1;i>=0;i--) {
            const I* f=field+4*(n*i+y/k);
            I g=k*f[2]+(y%k+bottom)*(f[3]-f[2]);
            for(int p=k-1;p>=0;p--) {
                int h=k*i+p;
                full[h]+=g;
                if(full[h]>opt[h]){
                    loss+=full[h]-opt[h];
                    opt[h]=full[h];
                }
                row+=k*f[0]+(p+left)*(f[1]-f[0]);
                rent=std::max(rent,row);
                continuation=std::max(continuation,previous[h]);
                previous[h]=continuation+rent-loss;
            }
        }
    }
    I value=*std::max_element(previous.begin(),previous.end());
    for(I v:opt) value+=v;
    return value;
}
