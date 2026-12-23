#include <cmath>
#include <algorithm>
using namespace std;
inline double paircalc(double a,double b,double c,double d,double e,double &g1,double &g2,double &h1,double &h2) {
 double m=.5*(a+b),s=.5*(c+d),z=max(0.,b-a),w=max(0.,d-c);
 double A=sqrt(z*z+e*e),B=sqrt(w*w+e*e);
 double l=m-.5*A,r=m+.5*A,p=s-.5*B,q=s+.5*B;
 double x=max(0.,max(l,p)),y=min(r,q),pa=0,qa=0,pb=0,qb=0;
 if(y>x) {
   double h=y-x,C=.5*(x+y),v=h/(A*B),k=v*h*h/12;
   pa=v*(C-p);qa=(pa*(C-m)+k)/A;
   pb=v*(C-l);qb=(pb*(C-s)+k)/B;
 }
 x=max(max(l,0.),q); if (r>x) { double t=(r-x)/A;pa+=t;qa+=.5*t*(1-t); }
 x=max(max(p,0.),r); if (q>x) { double t=(q-x)/B;pb+=t;qb+=.5*t*(1-t); }
 g1=.5*pa-qa*z/A;g2=pa-g1;h1=.5*pb-qb*w/B;h2=pb-h1;
 return pa*m+qa*A+pb*s+qb*B;
}
// order H: t,r,x,y.  H=0 on boundaries. 
extern "C" double value(int n, double *H,double *L,double *g,double *gradL,double *base, signed char *flag,double eps) {
 int N=n*n,K=(n+1)*(n+1);
 double R=0;
 // parallel loop over each own rival type. Each thread writes only its own gradient row.
 #pragma omp parallel for schedule(static) reduction(+:R)
 for(int a=0;a<N;a++) {
  int k=a/n,l=a%n;
  double *hh=H+K*a,*gh=g+K*a;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int b=i*n+j, f=i*(n+1)+j, m=k*(n+1)+l;
   double* rh=H+K*b;
   double ll=hh[f],lu=hh[f+1],rl=hh[f+n+1],ru=hh[f+n+2];
   double l0=rh[m],l1=rh[m+1],r0=rh[m+n+1],r1=rh[m+n+2];
   int I=a*N+b,J=b*N+a;
   int fi=flag[I],fj=flag[J];
   double X=(fi&1)?-30:-L[I],Y=(fi&2)?-30:L[I];
   double S=(fj&1)?-30:-L[J],T=(fj&2)?-30:L[J];
   double aa,bb,cc,dd,gg,ii;
   R+=paircalc(base[b]+lu-ll+X,base[b+n]+ru-rl+X,base[a]+l1-l0+S,base[a+n]+r1-r0+S,eps,aa,bb,gg,ii);
   R+=paircalc(base[j*n+i]+ll-rl+Y,base[j*n+i+n]+lu-ru+Y,base[l*n+k]+l0-r0+T,base[l*n+k+n]+l1-r1+T,eps,cc,dd,gg,ii);
   gh[f]+=cc-aa;gh[f+1]+=aa+dd;gh[f+n+1]-=cc+bb;gh[f+n+2]+=bb-dd;
   gradL[I]=(cc+dd)-(aa+bb);
  }
 }
 return R;
}
