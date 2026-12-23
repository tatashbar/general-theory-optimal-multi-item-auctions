#include <cmath>
#include <algorithm>
using namespace std;
extern "C" double score(int n, double* F,double* O,double *grad, double e,double *Q,double* Q2, double* prob){
 double R=0;
 #pragma omp parallel for reduction(+:R)
 for(int j=0;j<n;j++)for(int i=0;i<n;i++)for(int k=0;k<n;k++)for(int l=0;l<n;l++){
   int s=((i*n+j)*n+k)*n+l, t=((k*n+l)*n+i)*n+j, h=n*n*n;
   double m=(F[s]+F[s+h])*.5, d=F[s+h]-F[s], a=sqrt(d*d+e*e);
   a=d<0?e:a; double b=std::max(0.,O[t+h]-O[t]); b=sqrt(b*b+e*e);
   m+=Q[s]; double L=m-.5*a, U=m+.5*a, T=(O[t]+O[t+h]-b)*.5, V=T+b; T+=Q2[t]; V+=Q2[t];
   double A=max(L,0.), x=max(A,T), y=min(U,V), p=0,q=0;
   if(y>x){
      double C=(x+y)*.5, w=(y-x)/a, w1=w*(C-T)/b;
      p=w1; q=(w1*(C-m)+w*(y-x)*(y-x)/(12*b))/a;
   }
   x=max(A,V);
   if(U>x){ double w=(U-x)/a; p+=w; q+=w*(1-w)*.5; }
   prob[s]=p; R+=m*p+a*q; if(d<0) d=0;
   grad[s]+=p*.5-q*d/a;
   grad[s+h]+=p*.5+q*d/a;
 }
 return R;
}
