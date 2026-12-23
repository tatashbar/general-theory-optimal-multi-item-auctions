// Verifier, all arithmetic exact. No solver or floating point.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <vector>
#include <random>
#include <stdexcept>
#include <string>
using namespace std;
using num=int64_t;
using Z=__int128_t;
constexpr int n=48,N=n*n,K=4,m=n*K,LIM=m+1;
constexpr num D=100000000;
using Mat=num[LIM][LIM];
using Cell=array<num,4>;
string dec(Z x) {
 if(x<0) return "-"+dec(-x);
 return x<10 ? string(1,'0'+int(x)) : dec(x/10)+char('0'+int(x%10));
}
void require(bool ok){if(!ok) throw runtime_error("integrity check failed");}
// X[i][j] and Y[j][i] at (i,j). Each row has a final zero at n.
// Overwrite each row with suffix sums. Scan discounts then premiums.
num best(int n,num X[][LIM],num Y[][LIM]){
 num f[LIM],g[LIM],a[LIM],b[LIM];f[n]=g[n]=a[n]=b[n]=0;
 for(int i=n-1;i>=0;i--){
  for(int j=n-1;j>=0;j--){ X[i][j]+=X[i][j+1];Y[i][j]+=Y[i][j+1]; }
  f[i]=f[i+1]+X[i][0];g[i]=g[i+1]+Y[i][0];
 }
 num res=0;
 for(int s=-1;s<=2*n;s++) {
  for(int i=n-1;i>=0;i--){
   int z=clamp(s-i,0,n);
   a[i]=a[i+1]+X[i][z];
   b[i]=b[i+1]+Y[i][z];
  }
  num r=-(num(1)<<60);
  for(int i=max(0,s-n);i<=min(s+1,n);i++){
   int j=s-i;
   num y=(j<0)?g[0]-b[0]:(j==n)?0:max(g[j]-b[j],g[j+1]-b[j+1]);
   num v=(j<0)?b[0]:(j==n)?0:max(b[j],b[j+1]);
   r=max(r,a[i]+y);
   res=max(res,r+f[i]-a[i]+v);
  }
 }
 for(int d=-n;d<=n;d++){
  for(int i=n-1;i>=0;i--){
   a[i]=a[i+1]+X[i][clamp(i-d+1,0,n)];
   b[i]=b[i+1]+Y[i][clamp(i+d,0,n)];
  }
  num r=-(num(1)<<60);
  for(int i=max(0,d-1);i<=min(n+d,n);i++){
   int j=i-d;
   num y=(j<0)?g[0]-b[0]:(j==n)?0:max(g[j]-b[j],g[j+1]-b[j+1]);
   num v=(j<0)?b[0]:(j==n)?0:max(b[j],b[j+1]);
   r=max(r,f[i]-a[i]+y);
   res=max(res,r+a[i]+v);
  }
 }
 return res;
}
num base(num i,num j){
 if(i==0)return 0;
 num u=j<i?1:i, v=j<i?i:j*(j+1);
 num x=(3*i*v-n*n*u)*D,y=2*n*v;
 return x/y+num(x%y>0);
}
vector<int32_t> read32(size_t length) {
 vector<int32_t> v(length);
 require(fread(v.data(),sizeof(int32_t),length,stdin)==length);
 return v;
}
vector<Cell> scores(){
 auto H=read32(N*(n-1)*(n-1)),L=read32(N*N);require(getchar()==EOF);
 vector<Cell> out(N*N);
 num maxabs=0, count=0;
 for(int z=0;z<N;z++){
  int k=z/n,l=z%n;
  auto h=[&](int i,int j)->num{
   if(i==0||i==n||j==0||j==n)return 0;
   return H[(z*(n-1)+(i-1))*(n-1)+j-1];
  };
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int id=z*N+i*n+j;
   num w=L[id];count+=w!=0;
   bool central=k<32&&l<32;
   bool stopX=k>=32&&i+1<=32, stopY=l>=32&&j+1<=32;
   bool noXonly=i+1<=16||stopX||(central&&32*(i+1)<=15*n);
   bool noYonly=j+1<=16||stopY||(central&&32*(j+1)<=15*n);
   bool noBoth=100000*(i+j+2)<=86192*n||(k>=32&&96*(i+j+2)<=109*n);
   bool banX=(stopX&&6*(i+j+2)<=7*n)||(noXonly&&noBoth);
   bool banY=noYonly&&noBoth;
   require(w==0||(!banX&&!banY&&(w>0?noXonly:noYonly)));
   num a=base(i,j)+h(i,j+1)-h(i,j);
   num b=base(i+1,j)+h(i+1,j+1)-h(i+1,j);
   num c=base(j,i)+h(i,j)-h(i+1,j);
   num d=base(j+1,i)+h(i,j+1)-h(i+1,j+1);
   out[id]={banX?-8*D:min(2*a,a+b)-2*w,banX?-8*D:max(2*b,a+b)-2*w,
            banY?-8*D:min(2*c,c+d)+2*w,banY?-8*D:max(2*d,c+d)+2*w};
   for(num e:out[id]) maxabs=max(maxabs,abs(e));
  }
 }
 require(maxabs<20000000000LL);
 cout<<"nonzero charges "<<count<<", largest absolute endpoint "<<maxabs<<"\n";
 return out;
}
// 4 times the capacity price, a and b in common units.
inline num rent(num a,num b){return min(a,b)<=0?0:3*min(a,b)+max(a,b);}
Z block(int z,const vector<Cell> &score){
 Mat X,Y;
 Z total=0;
 for(int a=0;a<=K;a++)for(int b=0;b<=K;b++)
 for(int u=0;u<=1;u++)for(int v=0;v<=1;v++){
  num sum=0;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int s=i*n+j;
   auto &f=score[z*N+s];auto &g=score[s*N+z];
   num t=(K-a)*g[0]+a*g[1],r=(K-b)*g[2]+b*g[3];
   for(int w=0;w<K;w++){
    num x=(K-w-u)*f[0]+(w+u)*f[1],y=(K-w-v)*f[2]+(w+v)*f[3];
    num px=rent(x,t),py=rent(y,r);
    sum+=px+py;
    for(int q=0;q<K;q++){
     X[K*i+w][K*j+q]=2*(4*x-px);
     Y[K*j+w][K*i+q]=2*(4*y-py);
    }
   }
  }
  for(int i=0;i<m;i++)X[i][m]=Y[i][m]=0;
  int weight=(a==0||a==K?1:2)*(b==0||b==K?1:2);
  total+=Z(weight)*(K*sum+best(m,X,Y));
 }
 return total;
}
void check_small();
int main(){
 check_small();auto s=scores();
 vector<Z> acc(N);
 #pragma omp parallel for schedule(dynamic)
 for(int z=0;z<N;z++) acc[z]=block(z,s);
 Z result=0;
 for(int k=0;k<n;k++){
  Z row=0;
  for(int l=0;l<n;l++)row+=acc[k*n+l];
  cout<<"row "<<k<<" "<<dec(row)<<"\n";
  result+=row;
 }
 const Z den=Z(16)*K*K*m*m*N*8*D*K;
 cout<<"upper "<<dec(result)<<" / "<<dec(den)<<"\n";
 require(result*100000000 < den*87695727);
 cout<<"PASS upper < 87695727/100000000\n";
}
// Exhaustive enumeration of the relaxed cuts by direct point evaluation.
num brute(int h, const Mat &X,const Mat &Y){
 num ans=0;
 for(int premium:{0,1})
 for(int c=(premium?-h:-1);c<=(premium?h:2*h);c++)
 for(int p=0;p<=h;p++) for(int k=0;k<=h;k++) {
  if(premium?p>k:k>p) continue;
  for(int l=0;l<=h;l++)for(int b=0;b<=h;b++) {
   if(premium){
    if(p-b<c-1||p-b>c||k-l<c-1||k-l>c)continue;
   }else if(k+b<c||k+b>c+1||p+l<c||p+l>c+1)continue;
   num val=0;
   for(int i=0;i<h;i++) for(int j=0;j<h;j++){
    bool h1=premium ? i-j<c : i+j>=c;
    bool h2=premium ? i-j>=c : i+j>=c;
    if(i>=(h1?k:p))val+=X[i][j];
    if(j>=(h2?l:b))val+=Y[j][i];
   }
   ans=max(ans,val);
  }
 }
 return ans;
}
void check_small(){
 mt19937 rng(42); Mat X,Y;
 for(int h=1;h<=9;h++) for(int test=0;test<128;test++){
  for(int i=0;i<h;i++){
   X[i][h]=Y[i][h]=0;
   for(int j=0;j<h;j++){
    X[i][j]=int(rng()%101)-50;Y[j][i]=int(rng()%101)-50;
   }
  }
  num check=brute(h,X,Y);
  require(best(h,X,Y)==check);
 }
 cout<<"PASS 1152 comparisons with exhaustive enumeration\n";
}
