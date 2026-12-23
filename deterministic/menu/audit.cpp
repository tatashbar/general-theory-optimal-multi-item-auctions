// Independent replay with suffix maximum over the later threshold.
// Input from audit.py, signed native 64-bit endpoints. Rows = own cells.
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include <cstdint>
using namespace std;
using I=int64_t;
using Z=__int128_t;
const int N=48,T=N*N,M=192;
using scores=array<I,4>;
using grid=array<array<I,M+1>,M>;
void show(Z x){if(x<0){cout<<'-';x=-x;}if(x>=10)show(x/10);cout<<int(x%10);}
inline I price(I s,I t){return min(s,t)<=0?0:2*(s+t)-abs(s-t);}
I solve(grid &x,grid &y){
 // Prefix sums instead of suffixes in each row
 for(int i=0;i<M;i++)for(int j=1;j<=M;j++){
  x[i][j]+=x[i][j-1];y[i][j]+=y[i][j-1];
 }
 I ans=0;
 for(bool disc:{true,false})for(int c=(disc?-1:-M);c<=(disc?2*M:M);c++){
  I lowX=0,highX=0, bestLater=-(I(1)<<60);
  I lowY[M+1]={},highY[M+1]={};
  for(int j=M-1;j>=0;j--){
   I pre=y[j][clamp(disc?c-j:j+c,0,M)];
   lowY[j]=lowY[j+1]+pre;
   highY[j]=highY[j+1]+(y[j][M]-pre);
  }
  for(int i=M;i>=0;i--){
   if(i!=M){
    I pre=x[i][clamp(disc?c-i:i+1-c,0,M)];
    lowX+=pre; highX+=x[i][M]-pre;
   }
   int j=disc?c-i:i-c;
   if(j> M||j< -1) continue;
   int u=clamp(j,0,M),v=clamp(j+1,0,M);
   bestLater=max(bestLater,(disc?lowX:highX)+max(highY[u],highY[v]));
   ans=max(ans,bestLater+(disc?highX:lowX)+max(lowY[u],lowY[v]));
  }
 }
 return ans;
}
int main(){
 vector<scores> s(T*T);
 if(!cin.read((char*)s.data(),s.size()*sizeof(scores)))return 1;
 vector<Z> result(T);
 #pragma omp parallel for schedule(dynamic)
 for(int z=0;z<T;z++){
  Z block=0;
  grid x,y;
  for(int a=0;a<=4;a++)for(int b=0;b<=4;b++) for(int c=0;c<4;c++){
   I cost=0;
   for(int i=0;i<M;i++){x[i][0]=0;y[i][0]=0;}
   for(int i=0;i<M;i++)for(int j=0;j<M;j++){
    int w=(i/4)*N+j/4;
    auto &own=s[w*T+z],&opp=s[z*T+w];
    auto blend=[](I l,I r,int h){return 4*l+(r-l)*h;};
    I xx=blend(own[0],own[1],i%4+(c&1)),yy=blend(own[2],own[3],j%4+(c>>1));
    I px=price(xx,blend(opp[0],opp[1],a)),py=price(yy,blend(opp[2],opp[3],b));
    cost+=px+py;
    x[i][j+1]=8*xx-2*px;y[j][i+1]=8*yy-2*py;
   }
   block+=Z(cost+solve(x,y))*(a%4?2:1)*(b%4?2:1);
  }
  result[z]=block;
 }
 for(int k=0;k<N;k++){
  Z row=0;for(int l=0;l<N;l++)row+=result[k*N+l];
  show(row);cout<<'\n';
 }
}
