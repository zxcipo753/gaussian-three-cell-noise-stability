#include "radial_core.hpp"
struct Integrands{I f[3],density;};
Integrands vals(I x,I y,I v,I w,const Param &p){
 I squares=p.rate*(sq(v)*sq(y)+sq(w)*sq(x)),vw=v*w,a=p.rate*x*y;
 UV b0=angular(a,0),b1=angular(a,1);
 I one=b1.u*vw-b1.v*squares;
 return {{b0.u*vw-b0.v*squares,one,one-first_mode*en(2*a)*(2*a*vw+.5*squares)},
 (4/p.d)*en((sq(x)+sq(y))/(I(1)+p.r)+p.beta*sq(x-y))};
}
// Bound the error from taking a minimum, on boxes with exact dyadic endpoints.
I gz[7],gw[7];
double integrate(double xl,double yl,double h,I v,I w,const Param &p,int depth){
 auto box=vals({xl,xl+h},{yl,yl+h},v,w,p);
 int branch=0;for(int i=1;i<3;i++)if(mid(box.f[i])<mid(box.f[branch]))branch=i;
 double defect=0;
 for(int i=0;i<3;i++)if(i!=branch)defect=max(defect,(box.f[branch]-box.f[i]).h);
 double loss=(I(defect)*box.density*h*h).h;
 if(depth<5 && loss>2e-5*h*h){
   double half=h*.5,total=0;
   for(int i=0;i<2;i++)for(int j=0;j<2;j++)
     total=dn(total+integrate(xl+i*half,yl+j*half,half,v,w,p,depth+1));
   return total;
 }
 I sum;
 for(int i=0;i<7;i++)for(int j=0;j<7;j++){
   auto z=vals(I(xl+h*.5)+(h*.5)*gz[i],I(yl+h*.5)+(h*.5)*gz[j],v,w,p);
   double val=min(z.f[0].l,min(z.f[1].l,z.f[2].l));
   sum=sum+z.density*val*gw[i]*gw[j];
 }
 return (sum*(h*.5)*(h*.5)-loss).l;
}
int main(int argc,char**argv){
 if(argc!=4 && argc!=5)return 2;
 int scale=argc==5?std::stoi(argv[4]):16;if(scale!=16 && scale!=32 && scale!=64)return 2;int groups=6*scale;
 int il=std::stoi(argv[1]),ih=std::stoi(argv[2]);if(il<400000||il>ih||ih>650000)return 2;
 load(true);Param p(I(il,ih)/I(1000000));vector<I> coeff(groups+1);std::ifstream f(argv[3],std::ios::binary);
 f.read((char*)coeff.data(),groups*sizeof(I));if(!f)return 2;for(auto v:coeff)if(!(v.l<=v.h && absval(v).h<50))return 2;
 std::ifstream nf("gauss.bin",std::ios::binary);nf.seekg((5+6)*32);for(int j=0;j<7;j++){double z[4];nf.read((char*)z,32);gz[j]={z[0],z[1]};gw[j]={z[2],z[3]};}if(!nf)return 2;
 double total=0;
 for(int i=0;i<24*scale;i++)for(int j=0;j<=i && j<groups;j++){
  double val=integrate(double(i)/scale,double(j)/scale,1./scale,coeff[min(i,groups)],coeff[j],p,0);
  total=dn(total+val*(i==j?1.:2.));
 }
 total=dn(total-1e-6);
 if(!std::isfinite(total))return 2;
 std::cout<<il<<" "<<ih<<" universal Gauss lower "<<std::setprecision(17)<<total<<"\n";
}
