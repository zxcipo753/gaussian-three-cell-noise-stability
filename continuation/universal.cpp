#include "radial_core.hpp"
// Lower-integrate the pointwise minimum over all three angular inequalities.
int main(int argc,char **argv){
 if(argc!=5)return 2;
 int il=std::stoi(argv[1]),ih=std::stoi(argv[2]),nscale=std::stoi(argv[3]);
 if(il<400000||il>ih||ih>650000||nscale<128||nscale>8192||(nscale&(nscale-1)))return 2;
 load(true); Param p(I(il,ih)/I(1000000));
 I coeff[97];std::ifstream f(argv[4],std::ios::binary);f.read((char*)coeff,96*sizeof(I));if(!f)return 2;
 for(auto z:coeff)if(!(z.l<=z.h && absval(z).h<1e12))return 2;
 auto grid0=grid(nscale);double total=0.;
 for(int i=0;i<int(grid0.size());i++){
   auto &x=grid0[i]; I v=coeff[min(96,x.group)],v2=sq(v);
   for(int k=0;k<=i && grid0[k].group<96;k++){
     auto &y=grid0[k];I w=coeff[y.group],vw=v*w,squares=p.rate*(v2*y.x2+sq(w)*x.x2),a=p.rate*x.x*y.x;
     UV pair0=angular(a,0),pair1=angular(a,1);
     I corr=first_mode*en(2*a);
     I t0=pair0.u*vw-pair0.v*squares;
     I t1=pair1.u*vw-pair1.v*squares;
     I t2=t1-corr*(2*a*vw+.5*squares);
     I worst(min(t0.l,min(t1.l,t2.l)),min(t0.h,min(t1.h,t2.h)));
     I density=(4/p.d)*en((x.x2+y.x2)/(I(1)+p.r)+p.beta*sq(x.x-y.x));
     total=dn(total+(density*worst*x.h*y.h*(i==k?1.:2.)).l);
   }
 }
 // The exterior negative cost is <1e-70 even with coefficients up to 1e12.
 total=dn(total-1e-70);
 if(!std::isfinite(total))return 2;
 std::cout<<il<<" "<<ih<<" "<<nscale<<" universal lower "<<std::setprecision(17)<<total<<"\n";
}
