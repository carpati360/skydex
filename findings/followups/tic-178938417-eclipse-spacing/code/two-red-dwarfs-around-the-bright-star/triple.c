/* Three-body model of TIC 178938417: eclipsing pair (bodies 0,1) + bright star (body 2).
   Units au, day, Msun. x = north, y = east, z = away from us. Newton + 1PN-like apsidal term for the pair.
   gcc -O3 -march=native -ffast-math -shared -fPIC triple.c -o triple.so -lm */
#include <math.h>
#include <string.h>
#define GG 2.959122082855911e-4
#define CL 173.1446326846693
static const double g8[9]={0.13020248308889008087881763,0.56116298177510838456196441,-0.38947496264484728640807860,
0.15884190655515560089621075,-0.39590389413323757733623154,0.18453964097831570709183254,0.25837438768632204729397911,
0.29501172360931029887096624,-0.60550853383003451169892108};
static double CQ=0,REL=1,TD=0;static int TIDE3=1,LTT=1; /* TIDE3=0: star 2 pulls the pair as one body (no perturbation) */ /* extra radial terms of the pair: CQ (au^2) from the spin bulge, TD (au^5) from tides */
void settide(int k){TIDE3=k;}
void setltt(int k){LTT=k;}
void setcq(double c,double rel,double td){CQ=c;REL=rel;TD=td;}
static double fi,f3,fo,b0,b1;              /* constants of one run */
/* y = pair separation (body 0 minus body 1), Y = bright star minus centre of the pair */
static inline void acc(const double *y,const double *Y,double *a,double *A){
  double r2=y[0]*y[0]+y[1]*y[1]+y[2]*y[2],r=sqrt(r2),g=-fi/(r2*r)*(1+REL*6*fi/(CL*CL*r)+CQ/r2+TD/(r2*r2*r)),p[3],q[3],s=0,t=0;
  if(!TIDE3){for(int k=0;k<3;k++)s+=Y[k]*Y[k];s=1/(s*sqrt(s));for(int k=0;k<3;k++){a[k]=g*y[k];A[k]=-fo*s*Y[k];}return;}
  for(int k=0;k<3;k++){p[k]=Y[k]-b1*y[k];q[k]=Y[k]+b0*y[k];s+=p[k]*p[k];t+=q[k]*q[k];}
  s=1/(s*sqrt(s));t=1/(t*sqrt(t));
  for(int k=0;k<3;k++){a[k]=g*y[k]+f3*(p[k]*s-q[k]*t);A[k]=-fo*(b0*p[k]*s+b1*q[k]*t);}}
static void step(double *z,double h){            /* z = y,Y,velocities */
  double a[6],c=0;
  for(int s=0;s<17;s++){double g=g8[s<9?s:16-s]*h;for(int k=0;k<6;k++)z[k]+=(c+g/2)*z[6+k];
    acc(z,z+3,a,a+3);for(int k=0;k<6;k++)z[6+k]+=g*a[k];c=g/2;}
  for(int k=0;k<6;k++)z[k]+=c*z[6+k];}
/* relative state of an orbit: position of "secondary minus primary" for given elements */
void kep2(double P,double e,double M,double i,double O,double w,double Mt,double *r,double *u){
  double n=2*M_PI/P,a=cbrt(GG*Mt/(n*n)),E;M=remainder(M,2*M_PI);E=M+e*sin(M);
  for(int k=0;k<50;k++){double d=(E-e*sin(E)-M)/(1-e*cos(E));E-=d;if(fabs(d)<1e-14)break;}
  double cE=cos(E),sE=sin(E),q=sqrt(1-e*e),X=a*(cE-e),Y=a*q*sE,ed=n/(1-e*cE),VX=-a*sE*ed,VY=a*q*cE*ed;
  double cO=cos(O),sO=sin(O),cw=cos(w),sw=sin(w),ci=cos(i),si=sin(i);
  double Px=cO*cw-sO*sw*ci,Py=sO*cw+cO*sw*ci,Pz=sw*si,Qx=-cO*sw-sO*cw*ci,Qy=-sO*sw+cO*cw*ci,Qz=cw*si;
  r[0]=Px*X+Qx*Y;r[1]=Py*X+Qy*Y;r[2]=Pz*X+Qz*Y;u[0]=Px*VX+Qx*VY;u[1]=Py*VX+Qy*VY;u[2]=Pz*VX+Qz*VY;}
static double sfun(const double *z){return z[0]*z[6]+z[1]*z[7];}
/* p: m0 m1 m2 | P1 e1 M1 i1 O1 w1 (body0 relative to body1, osculating at t0) | P2 e2 M2 i2 O2 w2 (bright star relative to pair)
   out rows: t_obs, kind(0: body0 behind=A,1=B), sky separation (au), sky speed (au/d), z of pair (au); fin: last state; returns count */
int run(const double *p,double t0,double t1,double h,int maxn,double *out,double *fin){
  double z[12],m0=p[0],m1=p[1],m2=p[2],mp=m0+m1,mt=mp+m2;fi=GG*mp;f3=GG*m2;fo=GG*mt;b0=m0/mp;b1=m1/mp;
  kep2(p[3],p[4],p[5],p[6],p[7],p[8],mp,z,z+6);kep2(p[9],p[10],p[11],p[12],p[13],p[14],mt,z+3,z+9);
  double s0=sfun(z),t=t0;int n=0;const double h0=h,ia=1/cbrt(GG*mp*p[3]*p[3]/(4*M_PI*M_PI));
  while(t<t1&&n<maxn){double o[12];h=h0*ia*sqrt(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);memcpy(o,z,96);step(z,h);double s1=sfun(z);
    if(s0<0&&s1>=0){double a=0,b=h,fa=s0,fb=s1,c=0,x[12];
      for(int k=0;k<40;k++){c=(k%3==2)?0.5*(a+b):(a*fb-b*fa)/(fb-fa);memcpy(x,o,96);step(x,c);double fc=sfun(x);
        if(fc<0){a=c;fa=fc;}else{b=c;fb=fc;}if(b-a<1e-9||fabs(fc)<1e-14)break;}
      double sep=hypot(x[0],x[1]),zp=-x[5]*m2/mt;
      if(sep<0.02){double *q=out+5*n++;q[0]=t+c+(LTT?zp/CL:0);q[1]=x[2]>0?0:1;q[2]=sep;q[3]=hypot(x[6],x[7]);q[4]=zp;}}
    s0=s1;t+=h;}
  if(fin)memcpy(fin,z,96);
  return n;}
/* overlap area of discs radius a (behind) and b at separation d, divided by pi a^2 */
double ov(double a,double b,double d){if(d>=a+b)return 0;double s=a<b?a:b;if(d<=fabs(a-b))return s*s/(a*a);
  double x=(d*d+a*a-b*b)/(2*d*a),y=(d*d+b*b-a*a)/(2*d*b);
  return (a*a*acos(x)+b*b*acos(y)-0.5*sqrt((-d+a+b)*(d+a-b)*(d-a+b)*(d+a+b)))/(M_PI*a*a);}
/* full width at half depth (days) and peak overlap for impact b, sky speed w */
void shape(double a,double b,double sep,double w,double *fw,double *pk){*pk=ov(a,b,sep);if(*pk<=0){*fw=0;return;}
  double lo=0,hi=sqrt((a+b)*(a+b)-sep*sep);for(int k=0;k<40;k++){double c=(lo+hi)/2;if(ov(a,b,hypot(sep,c))>*pk/2)lo=c;else hi=c;}
  *fw=2*lo/w;}
