#include <cmath>
#include <cstdio>
#include <vector>
#include <array>
#include <fstream>
#include <iomanip>
#include <omp.h>
using S=std::array<double,6>;
constexpr double pi=3.14159265358979323846, T=2*pi/1.2;
S f(S a,double d,double g,double c) {
 double x=a[0],y=a[1],j=1-3*x*x;
 return {y,-d*y+x-x*x*x+g*c,a[3],j*a[2]-d*a[3],a[5],j*a[4]-d*a[5]};
}
S add(S a,S b,double h){for(int i=0;i<6;i++) a[i]+=h*b[i];return a;}
struct Res {double l1,l2;std::vector<double> x;std::vector<std::array<double,3>> seq;};
Res run(double d,double g,int steps,int burn,int measure,double x0,double y0,double phi,bool save=false){
 double h=T/steps; S a={x0,y0,1,0,0,1}; std::vector<double> c(2*steps+1); for(int i=0;i<=2*steps;i++) c[i]=cos(pi*i/steps+phi);
 double l1=0,l2=0; Res r;
 for(int n=0;n<burn+measure;n++){
  for(int k=0;k<steps;k++){
   S k1=f(a,d,g,c[2*k]),k2=f(add(a,k1,h/2),d,g,c[2*k+1]),k3=f(add(a,k2,h/2),d,g,c[2*k+1]),k4=f(add(a,k3,h),d,g,c[2*k+2]);
   for(int i=0;i<6;i++) a[i]+=h*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6;
  }
  double r1=hypot(a[2],a[3]); a[2]/=r1;a[3]/=r1;
  double dot=a[2]*a[4]+a[3]*a[5];a[4]-=dot*a[2];a[5]-=dot*a[3];
  double r2=hypot(a[4],a[5]); a[4]/=r2;a[5]/=r2;
  if(n>=burn){l1+=log(r1);l2+=log(r2);
   if(save){r.x.push_back(a[0]);r.seq.push_back({(double)(n-burn+1),l1/((n-burn+1)*T),l2/((n-burn+1)*T)});}
  }
 }
 r.l1=l1/(measure*T);r.l2=l2/(measure*T);return r;
}

int main(){
 std::ofstream bif("work/bif.csv");bif<<"gamma,lambda1,lambda2,x\n";
 std::vector<Res> b(601);
 #pragma omp parallel for
 for(int i=0;i<=600;i++) b[i]=run(.2,i*.001,128,500,300,.99576,0,0,true);
 for(int i=0;i<=600;i++) for(double v:b[i].x)bif<<std::setprecision(12)<<i*.001<<","<<b[i].l1<<","<<b[i].l2<<","<<v<<"\n";
 bif.close();
 std::vector<Res> grid(46*56);
 #pragma omp parallel for
 for(int i=0;i<46*56;i++) grid[i]=run(.05+.01*(i/56),.05+.01*(i%56),128,300,300,.99576,0,0);
 std::ofstream map("work/map.csv");map<<"delta,gamma,lambda1,lambda2\n";
 for(int i=0;i<46*56;i++)map<<std::setprecision(12)<<.05+.01*(i/56)<<","<<.05+.01*(i%56)<<","<<grid[i].l1<<","<<grid[i].l2<<"\n";
 std::ofstream cv("work/convergence.csv");cv<<"phase,steps,periods,lambda1,lambda2\n";
 for(double phi:{0.,-.197448}) for(int st:{128,256,512}){
 auto r=run(.2,.28,st,500,10000,.99576,0,phi,true);
 for(int n:{500,1000,2000,5000,10000})cv<<std::setprecision(12)<<phi<<","<<st<<","<<n<<","<<r.seq[n-1][1]<<","<<r.seq[n-1][2]<<"\n";
 }
}
