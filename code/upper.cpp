// New verifier for Atashbar, version 1.3, Annex C, using its stream.z.
// Compile with g++ -O3 -std=c++17 -fopenmp upper.cpp -lz
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>
#include <array>
#include <cstdint>
#include <cassert>
#include <string>
#include <zlib.h>
using namespace std;
using I=int64_t;
using Z=__int128_t;
const int n=36, range=(n-1)*n;
static I H[n+1][n+1][n][n];
static string dec(Z v){return v>=10?dec(v/10)+char('0'+v%10):string(1,char('0'+v));}
static void read_field(const char* file){
  ifstream f(file,ios::binary); assert(f.good());
  vector<unsigned char> data((istreambuf_iterator<char>(f)),{});
  uLongf len=2*range*(range-1);
  vector<unsigned char> out(len);
  int rc=uncompress(out.data(),&len,data.data(),data.size());
  assert(rc==Z_OK && len==out.size());
  size_t p=0;
  for(int r=0;r<range;r++)for(int s=r+1;s<range;s++){
    I a=0;
    for(int t=0;t<4;t++) a+=I(out[p++])<<(8*t);
    if(a>=(I(1)<<31))a-=I(1)<<32;
    H[1+r/n][1+s/n][r%n][s%n]=a;
    H[1+s/n][1+r/n][s%n][r%n]=-a;
  }
  assert(p==len);
}
int main(int argc,char**argv){
#ifdef NDEBUG
#error Keep assertions enabled
#endif
  assert(argc==4);read_field(argv[1]);
  const int K=stoi(argv[2]), mult=stoi(argv[3]), M=n*K;
  assert(K>=1&&K<=128&&mult>=1&&mult<=4);
  const I D=100000000LL*mult;
  auto face=[&](int i,int j,int k,int l)->I{
    if(i==0)return 0;
    I h=j<i?1:i, d=j<i?i:j*(j+1);
    I num=D*(3*i*d-n*n*h);
    return (num+(num>0?2*n*d-1:0))/(2*n*d)+mult*(H[i][j+1][k][l]-H[i][j][k][l]);
  };
  auto edge=[&](int i,int j,int k,int l){
    I a=face(i,j,k,l),b=face(i+1,j,k,l);
    array<I,2> s=b<a?array<I,2>{a+b,a+b}:array<I,2>{2*a,2*b};
    for(I v:s)assert(v>=-3600000000LL*mult&&v<=322000000LL*mult);
    return s;
  };
  // An unmaximized suffix has M terms. A path counts at most 2*M^2 positive terms.
  assert(Z(3600000000LL)*mult*K*M<INT64_MAX);
  assert(Z(322000000LL)*mult*K*2*M*M<INT64_MAX);
  vector<Z> part(n*n);
  #pragma omp parallel for schedule(dynamic)
  for(int pair=0;pair<n*n;pair++){
    int j=pair/n,l=pair%n;
    if(j>l)continue;
    array<I,2> a[n][n],b[n][n];
    for(int i=0;i<n;i++)for(int k=0;k<n;k++){
      a[k][i]=edge(i,j,k,l);b[k][i]=edge(k,l,i,j);
    }
    Z ans=0;
    for(int sy=0;sy<=1;sy++)for(int sx=0;sx<=1;sx++){
      vector<I> down(M+1),col(M),take(M);
      for(int y=M-1;y>=0;y--){
        I running=0,best=0,east=0;
        int k=y/K,q=y%K+sy;
        for(int i=n-1;i>=0;i--){
          I B=b[k][i][0]*(K-q)+b[k][i][1]*q;
          I step=a[k][i][0]-a[k][i][1];
          I A=K*a[k][i][1]+(1-sx)*step;
          for(int x=(i+1)*K-1;x>=i*K;--x,A+=step){
            col[x]+=B;take[x]=max(take[x],col[x]);
            running+=A;best=max(best,running);
            east=max(east+take[x],down[x]+best);
            down[x]=east;
          }
        }
      }
      ans+=down[0];
    }
    part[pair]=ans*(j==l?1:2);
  }
  Z val=0;for(Z v:part)val+=v;
  Z den=Z(4)*D*n*n*M*M*K,scale=10000000000000000LL;
  cout<<"K "<<K<<" multiplier "<<mult<<" upper "<<dec(val)<<"/"<<dec(den)
    <<" ceiling in 1e-16 units "<<dec((scale*val+den-1)/den)<<endl;
}
