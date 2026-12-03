// Fixed-mass Gaussian linear-score partitions. Rows of each output are the
// three squared first moments. A final block holds three shared facet lengths
// per grid point for the regular score triangle.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
using V=std::array<double,2>;
using Triple=std::array<double,3>;
#ifndef GAUSS_ORDER
#define GAUSS_ORDER 32
#endif
constexpr int nq=GAUSS_ORDER;
constexpr double pi=3.14159265358979323846;
double dot(V a,V b){return a[0]*b[0]+a[1]*b[1];}
double phi(double x){return .39894228040143267794*std::exp(-.5*x*x);}
double cdf(double x){return .5*std::erfc(-x/std::sqrt(2.));}
struct Quad {
 std::array<double,nq> s{},w{}; bool perfectly_correlated=false;
 explicit Quad(double angle){
  perfectly_correlated=std::abs(angle-pi/2)<1e-14;
  for(int i=0;i<nq;i++){
   double x=std::cos(pi*(i+.75)/(nq+.5)),der=0;
   for(int k=0;k<10;k++){double a=1,b=x;for(int n=2;n<=nq;n++){double c=((2*n-1)*x*b-(n-1)*a)/n;a=b;b=c;} der=nq*(a-x*b)/(1-x*x);double step=b/der; x-=step;if(std::abs(step)<2e-16)break;}
   double th=(1+x)*angle/2;s[i]=std::sin(th);w[i]=angle/((1-x*x)*der*der*2*pi);
  }
 }
 double prob(double a,double b)const{
  if(perfectly_correlated)return cdf(std::min(a,b));
  double q=cdf(a)*cdf(b);
  for(int i=0;i<nq;i++){double v=s[i];double e=(a-b)*(a-b)/(1-v*v)+2*a*b/(1+v);q+=w[i]*std::exp(-e/2);}
  return q;
 }
};
struct Fan{
 V n[3],tang[3]; Quad q1,q2;
 Fan(double a,double b):q1(pi/2-a),q2(pi/2-b){
  n[0]={-1,0}; n[1]={-std::cos(a),-std::sin(a)};n[2]={std::cos(b),-std::sin(b)};
  tang[0]={0,-1};tang[1]={-std::sin(a),std::cos(a)};tang[2]={std::sin(b),std::cos(b)};
 }
 V mass(V z)const{double a=dot(z,n[0]),b=dot(z,n[1]),c=dot(z,n[2]);return {q1.prob(a,b),q2.prob(-a,c)};}
 void moments(V z,V &m1,V &m2,Triple &f)const{
  for(int e=0;e<3;e++)f[e]=phi(dot(z,n[e]))*cdf(dot(z,tang[e]));
  for(int k=0;k<2;k++){m1[k]=f[0]*n[0][k]+f[1]*n[1][k];m2[k]=-f[0]*n[0][k]+f[2]*n[2][k];}
 }
 bool solve(V p,V &z,Triple &out,Triple &fac,double &res)const{
  for(int it=0;it<85;it++){
   V y=mass(z),m1,m2;moments(z,m1,m2,fac);
   double r0=p[0]-y[0],r1=p[1]-y[1],err=std::hypot(r0,r1);
   if(err<3e-13){V m3={-m1[0]-m2[0],-m1[1]-m2[1]};out={dot(m1,m1),dot(m2,m2),dot(m3,m3)};res=err;return true;}
   double det=m1[0]*m2[1]-m1[1]*m2[0];if(std::abs(det)<1e-20)return false;
   V step={(m2[1]*r0-m1[1]*r1)/det,(m1[0]*r1-m2[0]*r0)/det};
   bool ok=false;
   for(double a=1;a>1e-10;a/=2){V zz={z[0]+a*step[0],z[1]+a*step[1]};V v=mass(zz);if(std::hypot(p[0]-v[0],p[1]-v[1])<err){z=zz;ok=true;break;}}
   if(!ok)return false;
  }
  return false;
 }
};
int main(int argc,char**argv){
 if(argc!=4)return 2;
 int N=std::atoi(argv[1]),K=std::atoi(argv[2]);std::vector<V> pts,ang;
 for(int i=1;i<=N/3;i++)for(int j=i;j<=(N-i)/2;j++)pts.push_back({(N-i-j)/(double)N,j/(double)N});
 for(int i=0;i<K;i++)for(int j=0;j<=K-i;j++)if(j<K && i+j>0)ang.push_back({pi*i/K,pi*j/K});
 int P=pts.size(),A=ang.size();std::vector<Triple> out(P*A),ref(P);
 std::atomic<int> next(0),bad(0);std::vector<double> errors(A);
 auto work=[&](){int k;while((k=next++)<A){
  Fan fan(ang[k][0],ang[k][1]);V z={0,0};
  for(int idx=0;idx<P;idx++){Triple fac;double err=0;
   if(!fan.solve(pts[idx],z,out[idx*A+k],fac,err)){z={0,0};if(!fan.solve(pts[idx],z,out[idx*A+k],fac,err)){bad++;continue;}}
   errors[k]=std::max(err,errors[k]);
   if(std::abs(ang[k][0]-pi/3)<1e-12&&std::abs(ang[k][1]-pi/3)<1e-12)ref[idx]=fac;
  }
 }};
 std::vector<std::thread> threads;for(int i=0;i<8;i++)threads.emplace_back(work);for(auto &t:threads)t.join();
 std::fprintf(stderr,"N=%d K=%d nodes=%d fans=%d failed=%d max residual %.3g\n",N,K,P,A,(int)bad,*std::max_element(errors.begin(),errors.end()));
 if(bad)return 1;
 FILE* f=std::fopen(argv[3],"wb");if(!f)return 3;std::fwrite(out.data(),sizeof(Triple),out.size(),f);std::fwrite(ref.data(),sizeof(Triple),ref.size(),f);return std::fclose(f);
}
