#include <cmath>
#include <cstdio>
#include <array>
#include <algorithm>
#include <omp.h>
using V=std::array<double,6>;
const double PI=acos(-1.0), H=2*PI/1.2/128;
V rhs(const V &z,double d,double g,double cs){
 double a=1-3*z[0]*z[0];
 return {z[1],z[0]-z[0]*z[0]*z[0]-d*z[1]+g*cs,z[3],a*z[2]-d*z[3],z[5],a*z[4]-d*z[5]};
}
double run(double d,double g,double &second){
 V z={.99576,0,1,0,0,1};
 double s=0,s2=0,cosine[257];
 for(int j=0;j<257;j++) cosine[j]=cos(2*PI*j/256);
 for(int p=0;p<600;p++){
  for(int i=0;i<128;i++){
   V a=rhs(z,d,g,cosine[2*i]),b,c,e,j;
   for(int k=0;k<6;k++)j[k]=z[k]+H/2*a[k];
   b=rhs(j,d,g,cosine[2*i+1]);
   for(int k=0;k<6;k++)j[k]=z[k]+H/2*b[k];
   c=rhs(j,d,g,cosine[2*i+1]);
   for(int k=0;k<6;k++)j[k]=z[k]+H*c[k];
   e=rhs(j,d,g,cosine[2*i+2]);
   for(int k=0;k<6;k++)z[k]+=H/6*(a[k]+2*b[k]+2*c[k]+e[k]);
  }
  double r=hypot(z[2],z[3]); z[2]/=r; z[3]/=r;
  double dot=z[2]*z[4]+z[3]*z[5]; z[4]-=dot*z[2]; z[5]-=dot*z[3];
  double r2=hypot(z[4],z[5]); z[4]/=r2; z[5]/=r2;
  if(p>=300){s+=log(r);s2+=log(r2);}
 }
 second=s2/(300*128*H);
 return s/(300*128*H);
}
int main(){
 double out[2576][2];
 #pragma omp parallel for schedule(dynamic)
 for(int n=0;n<2576;n++)out[n][0]=run((5+n/56)/100.0,(5+n%56)/100.0,out[n][1]);
 puts("delta,gamma,lambda1,lambda2");
 for(int n=0;n<2576;n++)printf("%.2f,%.2f,%.10f,%.10f\n",(5+n/56)/100.,(5+n%56)/100.,out[n][0],out[n][1]);
}
