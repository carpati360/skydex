/* Three Newtonian point masses, 6th-order Yoshida symplectic steps. Reports every sky-plane minimum of the inner pair (bodies 0, 1).
   gcc -O3 -march=native -shared -fPIC -o threebody.so threebody.c -lm */
#include <math.h>
#include <string.h>
static const double W[4]={1.31518632068391121888,-1.17767998417887100694,0.23557321335935813368,0.78451361047755726382};
static void acc(const double*m,const double*x,double*a){const double G=2.9591220828559e-4;memset(a,0,72);
 for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){double d[3],r2=0;for(int k=0;k<3;k++){d[k]=x[3*j+k]-x[3*i+k];r2+=d[k]*d[k];}double f=G/(r2*sqrt(r2));for(int k=0;k<3;k++){a[3*i+k]+=f*m[j]*d[k];a[3*j+k]-=f*m[i]*d[k];}}}
static void step(const double*m,double*x,double*v,double h){double a[9];for(int s=0;s<7;s++){double w=h*(s<3?W[3-s]:s==3?W[0]:W[s-3]);
 for(int i=0;i<9;i++)x[i]+=.5*w*v[i];acc(m,x,a);for(int i=0;i<9;i++)v[i]+=w*a[i];for(int i=0;i<9;i++)x[i]+=.5*w*v[i];}}
static double g(const double*x,const double*v){return (x[3]-x[0])*(v[3]-v[0])+(x[4]-x[1])*(v[4]-v[1]);}
/* out rows: time, sky separation, sky speed, z1-z0 (z away from us), z0, z1, signed offset on y axis */
int run(const double*m,const double*x0,const double*v0,double t0,double t1,double h,double*out,int nmax){
 double x[9],v[9],a[9],px[9],pv[9];memcpy(x,x0,72);memcpy(v,v0,72);double t=t0,g0=g(x,v);int n=0;
 while((t1-t)*h>0&&n<nmax){memcpy(px,x,72);memcpy(pv,v,72);step(m,x,v,h);double g1=g(x,v);
  if((h>0&&g0<0&&g1>=0)||(h<0&&g0>0&&g1<=0)){double y[9],u[9];memcpy(y,px,72);memcpy(u,pv,72);double s=h*g0/(g0-g1);step(m,y,u,s);
   for(int it=0;it<6;it++){acc(m,y,a);double dx=y[3]-y[0],dy=y[4]-y[1],du=u[3]-u[0],dv=u[4]-u[1],gg=dx*du+dy*dv,gd=du*du+dv*dv+dx*(a[3]-a[0])+dy*(a[4]-a[1]);double d=-gg/gd;if(fabs(d)>fabs(h))break;step(m,y,u,d);s+=d;if(fabs(d)<1e-9)break;}
   double*o=out+7*n++;o[0]=t+s;o[1]=hypot(y[3]-y[0],y[4]-y[1]);o[2]=hypot(u[3]-u[0],u[4]-u[1]);o[3]=y[5]-y[2];o[4]=y[2];o[5]=y[5];o[6]=y[4]-y[1];}
  g0=g1;t+=h;}return n;}
void path(const double*m,const double*x0,const double*v0,double h,int n,int every,double*out){double x[9],v[9];memcpy(x,x0,72);memcpy(v,v0,72);for(int i=0;i<n;i++){memcpy(out+9*i,x,72);for(int k=0;k<every;k++)step(m,x,v,h);}}
