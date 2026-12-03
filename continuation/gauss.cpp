#include "radial_core.hpp"
struct Node{I x,w,ex;int bin,group;};
int mode_table[25][50];
UV branches(I a,int i,int j,const std::string &mode){
    if(mode=="sharp"||mode=="D"){
        int m=mode=="D"||min(i,j)>=6?0:(min(i,j)<4&&max(i,j)>=6?1:2);
        return angular(a,m);
    }
    i=min(24,i);j=min(24,j);
    int w[3]={mode_table[i][j],mode_table[i][25+j],64-mode_table[i][j]-mode_table[i][25+j]};
    UV t;for(int z=0;z<3;z++)if(w[z]){auto b=angular(a,z);t.u=t.u+b.u*(w[z]/64.);t.v=t.v+b.v*(w[z]/64.);}
    return t;
}
int main(int argc,char **argv){
 if(argc<6)return 2;
 load();
 int il=std::stoi(argv[1]),ih=std::stoi(argv[2]),scale=std::stoi(argv[3]);std::string mode=argv[4];
 if(il<400000||il>ih||ih>650000||scale<32||scale>1024||(scale&(scale-1)))return 2;
 Param p(I(il,ih)/I(1000000));
 if(mode!="sharp"&&mode!="D"){
   std::ifstream f(mode+".txt");for(auto &row:mode_table)for(int &w:row)f>>w;if(!f)return 2;
   for(int i=0;i<25;i++)for(int j=0;j<25;j++)
     if(mode_table[i][j]!=mode_table[j][i]||mode_table[i][25+j]!=mode_table[j][25+i]||mode_table[i][j]<0||
       mode_table[i][25+j]<0||mode_table[i][j]+mode_table[i][25+j]>64)return 2;
 }
 I gz[9][8],gw[9][8];std::ifstream nf("gauss.bin",std::ios::binary);
 for(int n=5;n<=8;n++)for(int j=0;j<n;j++){double a[4];nf.read((char*)a,32);gz[n][j]={a[0],a[1]};gw[n][j]={a[2],a[3]};}if(!nf)return 2;
 vector<Node> nodes;vector<I> cell,weight;vector<double> center;
 for(double x=0;x<24;){
   double h=x<4?1./scale:(x<8?min(1./32,4./scale):min(.0625,16./scale));
   int ng=h<=1./128?5:h<=1./32?6:7;
   if(h>.015625 && ng==6 && h>1./32)return 2;
   // Each panel satisfies (h/2)^(2*ng)<=2^-70.
   if(std::pow(h/2,2*ng)>std::ldexp(1.,-70))return 2;
   int bin=cell.size(),g=int(16*x);
   for(int j=0;j<ng;j++){
     I xx=I(x+h/2)+(h/2)*gz[ng][j];nodes.push_back({xx,(h/2)*gw[ng][j],en(.5*sq(xx)),bin,g});
   }
   cell.push_back(I(x,x+h));x+=h;
 }
 // Enclose j on every panel, by Gauss integration in y for each possible real x.
 // For x<=6 the negligible upper tail is included as well.
 for(I x:cell){
   I v;int g=int(8*x.l);
   for(auto &y:nodes){
     auto uv=branches(p.rate*x*y.x,g,y.group/2,mode);
     v=v+p.r*p.jcoef*y.w*sq(y.x)*en(sq(y.x-p.r*x)/p.d)*uv.v;
   }
   // Analytic one-dimensional quadrature error <= 24*3*2e5*2^-70.
   weight.push_back({dn(v.l-1e-12),up(v.h+1e-12)});
 }
 double minj=10;for(auto j:weight)minj=min(minj,j.l);if(minj<=1./512)return 3;
 int n=nodes.size(),bins=cell.size();
 vector<double> avg(bins),vol(bins);double den=0;
 for(auto &y:nodes)den+=mid(y.w)*exp(-pow(mid(y.x),2))/weight[y.bin].l;
 // A bounded center from representative bin pairs; no accuracy premise.
 center.resize(bins);
 for(int i=0;i<bins;i++){
   double x=mid(cell[i]);double r=mid(p.r),d=1-r*r;
   for(int k=0;k<bins;k++){
     double y=mid(cell[k]);int g=int(8*cell[i].l),h=int(8*cell[k].l);
     double U=mid(branches(I(2*r*x*y/d),g,h,mode).u);
     avg[i]+=(cell[k].h-cell[k].l)*U/d*exp(-pow(y-r*x,2)/d)/weight[k].l/den;
   }
 }
 double cavg=0;for(auto &y:nodes)cavg+=mid(y.w)*exp(-pow(mid(y.x),2))*avg[y.bin]/weight[y.bin].l/den;
 for(int i=0;i<bins;i++)center[i]=std::clamp(avg[i]-.5*cavg,-4.,4.);
 vector<I> sc(bins);for(int i=0;i<bins;i++)sc[i]=inv(root(I(weight[i].l)));
 const int G=96;vector<I> block(G*G),raw(G*G),cost(G);
 double H=0;
 for(int i=0;i<n;i++){
   auto &x=nodes[i];if(x.group<G) cost[x.group]=cost[x.group]+2*x.w*sq(x.ex)*weight[x.bin];
   for(int k=0;k<=i;k++){
     auto &y=nodes[k];I xy=x.x*y.x;
     I u=branches(p.rate*xy,x.group/2,y.group/2,mode).u;
     I joint=u/p.d*en(p.decay*(sq(x.x)+sq(y.x))+p.beta*sq(x.x-y.x));
     I b=2*(joint-x.ex*y.ex*(I(center[x.bin])+center[y.bin]))*sc[x.bin]*sc[y.bin];
     I vol=x.w*y.w;
     H=up(H+(sq(b)*vol*(k==i?1.:2.)).h);
     if(x.group<G && y.group<G){
       I a=vol*b*16, v=4*vol*x.ex*y.ex*joint;
       int idx=x.group*G+y.group;
       block[idx]=block[idx]+a;raw[idx]=raw[idx]+v;
       if(i!=k){idx=y.group*G+x.group;block[idx]=block[idx]+a;raw[idx]=raw[idx]+v;}
     }
   }
 }
 // Signed tensor Gauss errors using the analytic bounds in REPORT.md.
 // Squared kernel bound < 1e9 / minj^2, error per square of side L:
 // at most 5 * L^2 * 2^-70 * bound. Includes 1e-16 exterior.
 double herror=up(3e-9/(minj*minj));H=up(H+up(herror+1e-16));
 auto pad=[](I &a,double e){a={dn(a.l-e),up(a.h+e)};};
 for(I &a:block)pad(a,1e-13);
 for(I &a:raw)pad(a,1e-13);
 for(I &a:cost)pad(a,1e-13);
 std::ofstream f(argv[5],std::ios::binary);
 for(auto *v:{&block,&raw,&cost})for(auto a:*v){f.write((char*)&a.l,8);f.write((char*)&a.h,8);}
 if(!f||!std::isfinite(H))return 2;
 std::cout<<il<<" "<<ih<<" "<<scale<<" "<<mode<<" "<<std::setprecision(17)<<up(H)<<"\n";
}
