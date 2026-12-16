
/* Light, flux-weighted velocity and line width of a synchronous star in a circular Roche potential.
   q=M1/M2 (star 1 is the visible one), units of separation a, star 1 at origin, star 2 at x=1. phase 0 = star 1 farthest (companion in front).
   fill = polar-direction potential set by: volume radius = fill * volume radius of the lobe (solved by bisection). */
#include <math.h>
#define NT 48
#define NP 96
static double pot(double r,double l,double n,double Q){ /* Q=M2/M1 */
  return 1/r+Q*(1/sqrt(1-2*l*r+r*r)-l*r)+.5*(Q+1)*r*r*(1-n*n);}
static double L1(double Q){double a=1e-4,b=1-1e-4;for(int k=0;k<60;k++){double x=.5*(a+b);
  double d=-1/(x*x)+Q*(1/((1-x)*(1-x))-1)+(Q+1)*x; if(d<0)a=x;else b=x;}return .5*(a+b);}
static double rad(double W,double l,double n,double Q,double rm){double a=1e-5,b=rm;for(int k=0;k<40;k++){double r=.5*(a+b);if(pot(r,l,n,Q)>W)a=r;else b=r;}return .5*(a+b);}
static double vol(double W,double Q,double rm){double v=0;int nt=24,np=48;for(int i=0;i<nt;i++){double n=(i+.5)/nt,s=sqrt(1-n*n);for(int j=0;j<np/2;j++){double p=M_PI*(j+.5)/(np/2);double r=rad(W,s*cos(p),n,Q,rm);v+=r*r*r;}}
  return cbrt(v/(nt*np/2));}
/* out per phase: flux[nb], vel (units of a*Omega, flux weighted, rotation part), sig (rms of rotation velocity) */
int roche(double q,double fill,double inc,double T,double beta,int nb,const double*lam,const double*u,int nph,const double*ph,double*F,double*V,double*S,double*rv){
  double Q=1/q,xl=L1(Q),WL=pot(xl,1,0,Q),RL=vol(WL,Q,xl),W=WL;
  if(fill<.9999){double a=WL,b=WL*40;for(int k=0;k<40;k++){double m=.5*(a+b);if(vol(m,Q,xl)>fill*RL)a=m;else b=m;}W=.5*(a+b);}
  static double X[NT*NP][3],N[NT*NP][3],A[NT*NP],g[NT*NP];int m=0;double gs=0,as=0;
  for(int i=0;i<NT;i++){double n=-1+2*(i+.5)/NT,s=sqrt(1-n*n);for(int j=0;j<NP;j++){double p=2*M_PI*(j+.5)/NP;double l=s*cos(p),mu=s*sin(p);
    double r=rad(W,l,n,Q,xl);double x=r*l,y=r*mu,z=r*n,r3=r*r*r,d2=(x-1)*(x-1)+y*y+z*z,d3=d2*sqrt(d2);
    double gx=-x/r3-Q*(x-1)/d3-Q+(Q+1)*x,gy=-y/r3-Q*y/d3+(Q+1)*y,gz=-z/r3-Q*z/d3;double G=sqrt(gx*gx+gy*gy+gz*gz)+1e-9;
    X[m][0]=x;X[m][1]=y;X[m][2]=z;N[m][0]=-gx/G;N[m][1]=-gy/G;N[m][2]=-gz/G;
    double c=(N[m][0]*l+N[m][1]*mu+N[m][2]*n);if(c<.2)c=.2;A[m]=r*r/c;g[m]=G;as+=A[m];gs+=A[m]*pow(G,4*beta);m++;}}
  double g0=pow(gs/as,1/(4*beta+1e-12));if(beta<1e-6)g0=1;
  static double I[8][NT*NP];
  for(int k=0;k<m;k++){double t=T*pow(g[k]/g0,beta);for(int b=0;b<nb;b++){double x=14387.77/(lam[b]*t),x0=14387.77/(lam[b]*T);I[b][k]=(exp(x0)-1)/(exp(x)-1)*A[k];}}
  double si=sin(inc),ci=cos(inc);
  for(int h=0;h<nph;h++){double f=2*M_PI*ph[h];/* observer direction in corotating frame: companion in front at 0 */
    double ox=si*cos(f),oy=-si*sin(f),oz=ci;double sf[8]={0},vv=0,v2=0;
    for(int k=0;k<m;k++){double mu=N[k][0]*ox+N[k][1]*oy+N[k][2]*oz;if(mu<=0)continue;
      for(int b=0;b<nb;b++)sf[b]+=I[b][k]*mu*(1-u[b]*(1-mu));
      /* rotation velocity z x r; radial velocity (positive = receding) = -(v.o) */
      double v=-(-X[k][1]*ox+X[k][0]*oy),w=I[nb-1][k]*mu*(1-u[nb-1]*(1-mu));vv+=w*v;v2+=w*v*v;}
    for(int b=0;b<nb;b++)F[h*nb+b]=sf[b];V[h]=vv/sf[nb-1];S[h]=sqrt(v2/sf[nb-1]-V[h]*V[h]);}
  rv[0]=vol(W,Q,xl);rv[1]=RL;return 0;}
