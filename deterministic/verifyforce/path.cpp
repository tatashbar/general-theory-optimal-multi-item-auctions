#include <vector>
#include <cstdint>
#include <algorithm>
using I = std::int64_t;

// Ordered other cells are fixed. Raw scores laid out [i][k][a,b,c,d].
extern "C" I path(int N, int K, int tx, int ty, const I *raw){
    int M=N*K;
    std::vector<I> V(M+1,0), row(M,0), best(M,0);
    for (int x=M-1;x>=0;--x){
        int j=x/K, px=x%K+tx;
        I col=0, opt=0;
        for (int k=N-1;k>=0;--k) {
            const I* c=raw+4*(N*j+k);
            I a=c[0]*(K-px)+c[1]*px;
            for(int l=K-1;l>=0;--l){
                int y=k*K+l, py=l+ty;
                I b=c[2]*(K-py)+c[3]*py;
                row[y]+=a;
                best[y]=std::max(best[y],row[y]);
                col+=b;
                opt=std::max(opt,col);
                V[y]=std::max(V[y]+opt,V[y+1]+best[y]);
            }
        }
    }
    return V[0];
}
