#include "radial_core.hpp"
struct Node{I x,w,ex;int bin,group;};
int mode_table[49][98],groups=25;
int map_group(int raw){return groups==49?raw:raw/2;}
UV branches(I a,int i,int j,const std::string &mode){
    if(mode=="sharp"||mode=="D"){
        int m=mode=="D"||min(i,j)>=6?0:(min(i,j)<4&&max(i,j)>=6?1:2);
        return angular(a,m);
    }
    i=min(groups-1,i);j=min(groups-1,j);
    int w[3]={mode_table[i][j],mode_table[i][groups+j],64-mode_table[i][j]-mode_table[i][groups+j]};
    UV t;for(int z=0;z<3;z++)if(w[z]){auto b=angular(a,z);t.u=t.u+b.u*(w[z]/64.);t.v=t.v+b.v*(w[z]/64.);}
    return t;
}
int main(int argc,char **argv){
 if(argc<6)return 2;
 load(true);
 int il=std::stoi(argv[1]),ih=std::stoi(argv[2]),scale=std::stoi(argv[3]);std::string mode=argv[4];
 if(il<400000||il>ih||ih>650000||scale<16||scale>512||(scale&(scale-1)))return 2;
 Param p(I(il,ih)/I(1000000));
 if(mode!="sharp"&&mode!="D"){
   if(mode=="op-fine")groups=49;
   std::ifstream f(mode+".txt");for(int i=0;i<groups;i++)for(int j=0;j<2*groups;j++)f>>mode_table[i][j];if(!f)return 2;
   for(int i=0;i<groups;i++)for(int j=0;j<groups;j++)
     if(mode_table[i][j]!=mode_table[j][i]||mode_table[i][groups+j]!=mode_table[j][groups+i]||mode_table[i][j]<0||
       mode_table[i][groups+j]<0||mode_table[i][j]+mode_table[i][groups+j]>64)return 2;
 }
 I gz[9][8],gw[9][8];std::ifstream nf("gauss.bin",std::ios::binary);
 for(int n=5;n<=8;n++)for(int j=0;j<n;j++){double a[4];nf.read((char*)a,32);gz[n][j]={a[0],a[1]};gw[n][j]={a[2],a[3]};}if(!nf)return 2;
 vector<Node> nodes;vector<I> cell,weight;vector<double> center;
 for(double x=0;x<24;){
   double h=x<4 ? 1./scale : .0625;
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
 // Verify a smooth, piecewise-affine multiplier against the true radial weight.
 I cz[12];std::ifstream cf("cheb.bin",std::ios::binary);cf.read((char*)cz,sizeof(cz));if(!cf)return 2;
 int n=nodes.size(),bins=cell.size();
 vector<double> affine(bins),slope(bins); vector<I> inflate(bins),sc(n);
 for(int i=0;i<bins;i++){
   I jj[12],xx[12];double cm=mid(cell[i]),half=(cell[i].h-cell[i].l)*.5;int g=map_group(int(16*cell[i].l));
   for(int k=0;k<12;k++){
     xx[k]=I(cm)+half*cz[k];I v;
     for(auto &y:nodes){
       auto uv=branches(p.rate*xx[k]*y.x,g,map_group(y.group),mode);
       v=v+p.r*p.jcoef*y.w*sq(y.x)*en(sq(y.x-p.r*xx[k])/p.d)*uv.v;
     }
     jj[k]={dn(v.l-1e-12),up(v.h+1e-12)};
   }
   double r=1/std::sqrt(mid(jj[0])),l=1/std::sqrt(mid(jj[11]));
   affine[i]=(l+r)*.5;slope[i]=(r-l)/(mid(xx[0])-mid(xx[11]));
   double err=0;
   for(int k=0;k<12;k++){
     I m=I(affine[i])+slope[i]*(xx[k]-cm);
     err=max(err,absval(sq(m)*jj[k]-1).h);
   }
   I delta=5*I(err)+1e-7;
   if(delta.h>=.5 || !(fabs(affine[i])+fabs(slope[i])<120))throw std::runtime_error("multiplier certificate");
   inflate[i]=inv(root(I(1)-I(delta.h)));
 }
 vector<double> avg(bins),vol(bins);double den=0;
 for(int k=0;k<n;k++){
   auto &y=nodes[k];int i=y.bin;
   sc[k]=(I(affine[i])+slope[i]*(y.x-mid(cell[i])))*inflate[i];
   if(sc[k].l<=0||sc[k].h>32)throw std::runtime_error("multiplier sign/range");
   den+=mid(y.w)*exp(-pow(mid(y.x),2))*pow(mid(sc[k]),2);
 }
 for(int i=0;i<bins;i++){
   I all=(I(affine[i])+slope[i]*(cell[i]-mid(cell[i])))*inflate[i];
   if(all.l<=0||all.h>32)throw std::runtime_error("panel multiplier range");
 }
 // A bounded center from representative bin pairs; no accuracy premise.
 center.resize(bins);
 for(int i=0;i<bins;i++){
   double x=mid(cell[i]);double r=mid(p.r),d=1-r*r;
   for(int k=0;k<bins;k++){
     double y=mid(cell[k]);int g=map_group(int(16*cell[i].l)),h=map_group(int(16*cell[k].l));
     double U=mid(branches(I(2*r*x*y/d),g,h,mode).u);
     avg[i]+=(cell[k].h-cell[k].l)*U/d*exp(-pow(y-r*x,2)/d)*pow(affine[k]*mid(inflate[k]),2)/den;
   }
 }
 double cavg=0;for(auto &y:nodes)cavg+=mid(y.w)*exp(-pow(mid(y.x),2))*avg[y.bin]*pow(affine[y.bin]*mid(inflate[y.bin]),2)/den;
 for(int i=0;i<bins;i++)center[i]=std::clamp(avg[i]-.5*cavg,-4.,4.);

 const int G=96;vector<I> block(G*G),raw(G*G),cost(G);
 vector<I> action(n); vector<double> trial(G),grad(G); vector<I> fval(n); double trial_shift=0;
 if(argc>6){std::ifstream in(argv[6],std::ios::binary);in.read((char*)trial.data(),8*G);in.read((char*)&trial_shift,8);
   if(!in||!(fabs(trial_shift)<3))return 2;
   if(in.peek()!=EOF){in.read((char*)grad.data(),8*G);if(!in)return 2;}
   for(int k=0;k<G;k++)if(!(fabs(grad[k])<2 && fabs(trial[k])+.5*fabs(grad[k])<5))return 2;
   for(int i=0;i<n;i++){int k=nodes[i].group;if(k<G)
     fval[i]=I(trial[k])+grad[k]*(16*nodes[i].x-(k+.5));}
   for(double v:trial)if(!(fabs(v)<5))return 2;
 }
 double H=0;
 for(int i=0;i<n;i++){
   auto &x=nodes[i];
   for(int k=0;k<=i;k++){
     auto &y=nodes[k];I xy=x.x*y.x;
     auto uv=branches(p.rate*xy,map_group(x.group),map_group(y.group),mode);I u=uv.u;
     auto add_cost=[&](Node &xx,Node &yy){if(xx.group<G)cost[xx.group]=cost[xx.group]+
       2*xx.w*sq(xx.ex)*p.r*p.jcoef*yy.w*sq(yy.x)*en(sq(yy.x-p.r*xx.x)/p.d)*uv.v;};
     add_cost(x,y);if(i!=k)add_cost(y,x);
     I joint=u/p.d*en(p.decay*(sq(x.x)+sq(y.x))+p.beta*sq(x.x-y.x));
     I b=2*(joint-x.ex*y.ex*(I(center[x.bin])+center[y.bin]))*sc[i]*sc[k];
     if(argc>6){
       if(y.group<G)action[i]=action[i]+b*y.w*fval[k];
       if(k!=i && x.group<G)action[k]=action[k]+b*x.w*fval[i];
     }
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
 double herror=2e-6;H=up(H+up(herror+1e-16));
 auto pad=[](I &a,double e){a={dn(a.l-e),up(a.h+e)};};
 for(I &a:block)pad(a,1e-13);
 for(I &a:raw)pad(a,1e-13);
 for(I &a:cost)pad(a,1e-12);
 std::ofstream f(argv[5],std::ios::binary);
 for(auto *v:{&block,&raw,&cost})for(auto a:*v){f.write((char*)&a.l,8);f.write((char*)&a.h,8);}
 if(argc>6){
   I resid,q,norm;
   for(int j=0;j<G;j++)norm=norm+(sq(I(trial[j]))+sq(I(grad[j]))/12)/16;
   if(norm.l<.99||norm.h>1.01)return 2;
   for(int i=0;i<n;i++){
     I v=fval[i];
     I value=action[i];pad(value,1e-12);
     resid=resid+sq(value-I(trial_shift)*v)*nodes[i].w;
     q=q+v*value*nodes[i].w;
   }
   pad(q,1e-12);pad(resid,1e-5);
   q=q/norm;resid=resid/norm+1e-16;
   for(I z:{q,resid}){f.write((char*)&z.l,8);f.write((char*)&z.h,8);}
   for(int i=0;i<n && nodes[i].group<G;i++){
     double record[4]={double(nodes[i].group),mid(nodes[i].x),mid(nodes[i].w),mid(action[i])};
     f.write((char*)record,sizeof(record));
   }
 }
 if(!f||!std::isfinite(H))return 2;
 std::cout<<il<<" "<<ih<<" "<<scale<<" "<<mode<<" "<<std::setprecision(17)<<up(H)<<"\n";
}
