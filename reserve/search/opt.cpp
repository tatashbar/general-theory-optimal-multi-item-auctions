#include <cmath>
#include <algorithm>
using namespace std;
extern "C" double score(int N, double *F,double *C,double *G,double e){
 double R=0;
 #pragma omp parallel for reduction(+:R)
 for(int i=0;i<N;i++){
   double m=(F[2*i]+F[2*i+1])*.5, d=max(0.,F[2*i+1]-F[2*i]), a=sqrt(d*d+e*e);
   double T=C[2*i], V=C[2*i+1],b=V-T;
   double L=m-.5*a, U=m+.5*a;
   double A=max(L,0.), x=max(A,T), y=min(U,V), p=0,q=0;
   if(y>x){
      double O=(x+y)*.5, w=(y-x)/a, w1=w*(O-T)/b;
      p=w1; q=(w1*(O-m)+w*(y-x)*(y-x)/(12*b))/a;
   }
   x=max(A,V);
   if(U>x){ double w=(U-x)/a; p+=w; q+=w*(1-w)*.5; }
   double B=max(0.,T),r=0;
   if(V>0){
     if(V==T) r=V*min(1.,max(0.,(V-L)/a));
     else{
     x=max(B,L); y=min(U,V);
     if(y>x){double O=(x+y)*.5; r=(y-x)/b*(O*(O-L)+(y-x)*(y-x)/12)/a;}
     x=max(B,U); if(V>x) r+=(V-x)*(V+x)*.5/b;
     }
   }
   R+=m*p+a*q+r; G[2*i]=p*.5-q*d/a; G[2*i+1]=p*.5+q*d/a;
 }
 return R;
}
