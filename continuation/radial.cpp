#include "radial_core.hpp"
int main(int argc,char** argv){
  if(argc<5){std::cerr<<"lower upper scale mode [output block integrals] (endpoints in millionths; mode D, basic or sharp)\n";return 2;}
  load();int il=std::stoi(argv[1]),ih=std::stoi(argv[2]),nscale=std::stoi(argv[3]);std::string mode=argv[4];
  if(il<0||ih<il||ih>650000||ih<62500||nscale<128||(nscale&(nscale-1))|| (mode!="D"&&il<62500))return 2;
  I rr=I(il,ih)/I(1000000);rr.l=max(0.,rr.l);
  bool lag=mode=="D"; Param pj(rr),pk(lag?I(ih)/I(1000000):rr);
  I norm=lag?pk.r:rr; // for D use J_eff = upper_endpoint * J_r/r
  double cut=mode=="basic"?.625:.75;
  bool mixture=mode=="hs-mix"||mode=="op-mix"; int mix[25][50]={};
  if(mixture){std::ifstream mf(mode+".txt");for(auto &row:mix)for(auto &v:row)mf>>v;
    if(!mf)throw std::runtime_error("mixed table read");
    for(int i=0;i<25;i++)for(int k=0;k<25;k++)
      if(mix[i][k]!=mix[k][i]||mix[i][k+25]!=mix[k][i+25]||mix[i][k]<0||mix[i][k+25]<0
        ||mix[i][k]+mix[i][k+25]>64)throw std::runtime_error("mixed table validation");
  }
  auto c=grid(nscale);int n=c.size();
  vector<I> j(n),rows(n);vector<double> centers(n),invg(n);
  size_t size=size_t(n)*(n+1)/2;
  vector<I> joint(size); // density-scaled K on the triangular grid
  auto addj=[&](int i,int k,I v){j[i]=j[i]+(norm*pj.jcoef*c[k].x2*c[k].h*en(sq(c[k].x-pj.r*c[i].x)/pj.d)*v);};
  for(int i=0;i<n;i++)for(int k=0;k<=i;k++){
    I xy=c[i].x*c[k].x;
    int m=(lag || c[k].x.l>=cut)?0:(mode=="basic" || (c[k].x.h<=.5 && c[i].x.l>=cut)?1:2);
    UV uv;
    if(mixture) {
      int ii=min(24,c[i].group/2),kk=min(24,c[k].group/2);
      int w[3]={mix[ii][kk],mix[ii][kk+25],64-mix[ii][kk]-mix[ii][kk+25]};
      for(int z=0;z<3;z++)if(w[z]){auto pair=angular(pj.rate*xy,z);uv.u=uv.u+pair.u*(w[z]/64.);uv.v=uv.v+pair.v*(w[z]/64.);}
    }else uv=angular(pj.rate*xy,m);
    addj(i,k,uv.v);if(k!=i)addj(k,i,uv.v);
    I u=lag?angular(pk.rate*xy,0).u:uv.u;
    joint[size_t(i)*(i+1)/2+k]=u/pk.d*en(pk.decay*(c[i].x2+c[k].x2)+pk.beta*sq(c[i].x-c[k].x));
  }
  for(int i=0;i<n;i++){
    auto floor=I(1./4194304)/(I(1)+c[i].x)/(I(1)+c[i].x)/(I(1)+c[i].x);
    j[i].l=max(j[i].l,floor.l);invg[i]=up(1/j[i].l);
  }
  // A bounded numerical choice of center suffices. No libm call below supplies a proof bound.
  double den=0;
  for(int k=0;k<n;k++)den+=c[k].h*exp(-c[k].m*c[k].m)*invg[k];
  vector<double> row(n);
  for(int i=0;i<n;i++){
    for(int k=0;k<n;k++){
        int a=max(i,k),b=min(i,k);
        auto v=joint[size_t(a)*(a+1)/2+b];
        row[i]+=mid(v)*exp((c[i].m*c[i].m-c[k].m*c[k].m)*.5)*invg[k]*c[k].h/den;
    }
  }
  double avg=0;for(int i=0;i<n;i++)avg+=row[i]*exp(-c[i].m*c[i].m)*invg[i]*c[i].h/den;
  for(int i=0;i<n;i++)centers[i]=std::clamp(row[i]-.5*avg,-4.,4.);
  double H=0;
  // Optional orthonormal flat block compression. Upper bounds use the deliberately
  // smaller step weight j[i].l. Lower tests below use true mean-zero profiles instead.
  const int ng=96;
  vector<I> blocks(ng*ng), raw(ng*ng), costs(ng);
  vector<I> scale(n);
  vector<double> trial; vector<I> action(n);
  if(argc>6){trial.resize(ng);std::ifstream f(argv[6],std::ios::binary);f.read((char*)trial.data(),ng*8);if(!f)throw std::runtime_error("trial read");}
  for(int i=0;i<n;i++){scale[i]=inv(root(I(j[i].l)));}
  for(int i=0;i<n;i++)for(int k=0;k<=i;k++){
    double mult=i==k?1.:2.;
    I joint0=joint[size_t(i)*(i+1)/2+k],vol=I(c[i].h)*c[k].h;
    I corr=c[i].ex*c[k].ex*(I(centers[i])+centers[k]);
    I B=2*(joint0-corr)*scale[i]*scale[k];
    H=up(H+(sq(B)*vol*mult).h);
    int g=c[i].group,h=c[k].group;
    if(!trial.empty()){
        if(h<ng)action[i]=action[i]+B*c[k].h*trial[h];
        if(i!=k && g<ng)action[k]=action[k]+B*c[i].h*trial[g];
    }
    if(argc>5 && g<ng && h<ng){
      I val=B*vol*16; // block width=1/16
      I rawval=4*vol*c[i].ex*c[k].ex*joint0;
      blocks[g*ng+h]=blocks[g*ng+h]+val;raw[g*ng+h]=raw[g*ng+h]+rawval;
      if(i!=k){blocks[h*ng+g]=blocks[h*ng+g]+val;raw[h*ng+g]=raw[h*ng+g]+rawval;}
    }
  }
  if(argc>5){
    for(int i=0;i<n && c[i].group<ng;i++){
      // Compact test space, x<=6. Tail of j from y>24 is <1e-100 uniformly here.
      I jw(j[i].l,up(j[i].h+1e-100));
      costs[c[i].group]=costs[c[i].group]+2*sq(c[i].ex)*jw*c[i].h;
    }
    std::ofstream f(argv[5],std::ios::binary);for(auto* v:{&blocks,&raw,&costs})
      for(I a:*v){f.write((char*)&a.l,8);f.write((char*)&a.h,8);}
    if(!trial.empty()){
      for(int i=0;i<n;i++){double w[5]={c[i].h,double(c[i].group),action[i].l,action[i].h,j[i].l};f.write((char*)w,40);}
    }
    if(!f)throw std::runtime_error("block output");
  }
  H=up(H+1e-16);
  if(!std::isfinite(H))return 1;
  std::cout<<il<<" "<<ih<<" "<<nscale<<" "<<mode<<" "<<std::setprecision(17)<<up(H)<<"\n";
}
