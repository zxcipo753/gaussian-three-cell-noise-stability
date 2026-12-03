#pragma once
// C++20, IEEE binary64, round to nearest, compile without fast-math or contraction.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using std::vector;
using std::min;
using std::max;
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
struct I { double l,h; I(double v=0):l(v),h(v){} I(double a,double b):l(a),h(b){} };
double up(double x) { if(x==0) return std::numeric_limits<double>::denorm_min(); auto u=std::bit_cast<uint64_t>(x);return std::bit_cast<double>(x>0?u+1:u-1); }
double dn(double x) {return -up(-x);}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
    if(a.l>=0 && b.l>=0) return {dn(a.l*b.l),up(a.h*b.h)};
    double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
I inv(I a){if(!(a.l>0))throw std::runtime_error("reciprocal"); return {dn(1/a.h),up(1/a.l)};}
I operator/(I a,I b){return a*inv(b);}
I sq(I a){double p=max(0.,max(a.l,-a.h)),q=max(fabs(a.l),fabs(a.h));return {max(0.,dn(p*p)),up(q*q)};}
I root(I a){return {dn(sqrt(max(0.,a.l))),up(sqrt(max(0.,a.h)))};}
I absval(I a){return {max(0.,max(a.l,-a.h)),max(fabs(a.l),fabs(a.h))};}
double mid(I a){return (a.l+a.h)*.5;}
struct Table {vector<double> l,h;};
std::ifstream inp;
template<class T> void read(T* p,size_t n){inp.read(reinterpret_cast<char*>(p),n*sizeof(T));if(!inp)throw std::runtime_error("table read");}
Table table(size_t n){Table t;t.l.resize(n);t.h.resize(n);read(t.l.data(),n);read(t.h.data(),n);return t;}
Table coarse,fine,tab[6];vector<double> ag; I first_mode;
bool tight=false; vector<double> slopes_hi[6],slopes_lo[6],errs[6];
void load(bool refined=false){tight=refined;inp.open(tight?"tables-tight.bin":"tables.bin",std::ios::binary);coarse=table(701);fine=table(32769);
    int32_t n;read(&n,1);ag.resize(n);read(ag.data(),n);for(auto &t:tab)t=table(n);read(&first_mode.l,1);read(&first_mode.h,1);
    if(tight)for(int z=0;z<6;z++){
      for(int i=0;i<n-1;i++){
        I val(tab[z].l[i],tab[z].h[i]),nxt(tab[z].l[i+1],tab[z].h[i+1]);
        double h=ag[i+1]-ag[i];I slope=(nxt-val)/h;
        slopes_lo[z].push_back(slope.l);slopes_hi[z].push_back(slope.h);
        double m2=4*val.h;
        if(ag[i]>1){int k=int(std::upper_bound(ag.begin(),ag.end(),ag[i]/2)-ag.begin())-1;
          m2=min(m2,(16*I(tab[z].h[k])/sq(I(ag[i]))).h);}
        errs[z].push_back((I(m2)*h*h/8).h);
      }
    }
}
double expbound(double z,bool upper){if(z>700)return upper?1e-300:0;double a=max(0.,z)*32768;
    if(tight){unsigned j=unsigned(a);double frac=max(0.,z)-j/32768.;
      auto c=I(coarse.l[j>>15],coarse.h[j>>15])*I(fine.l[j&32767],fine.h[j&32767]);
      auto result=c*((I(1)-frac)+I(0,up(frac*frac*.5)));return upper?result.h:result.l;}
    unsigned i=upper?unsigned(a):unsigned(ceil(a));unsigned k=i>>15,m=i&32767;
    return upper?up(coarse.h[k]*fine.h[m]):dn(coarse.l[k]*fine.l[m]);}
I en(I z){return {expbound(z.h,false),expbound(z.l,true)};}
struct Param{I r,d,rate,jcoef,beta,decay,kappa; Param(I p):r(p),d(I(1)-sq(r)),rate(2*r/d),jcoef(4*inv(sq(d))),beta(r/d),decay((I(1)-r)/(2*(I(1)+r))),kappa(sq(r)/d){} };
struct UV{I u,v;};
UV angular(I a,int mode){
    int l=max(0,int(std::upper_bound(ag.begin(),ag.end(),a.l)-ag.begin())-1);
    int h=std::lower_bound(ag.begin(),ag.end(),a.h)-ag.begin();if(h>=int(ag.size()))throw std::runtime_error("a overflow");
    auto get=[&](int z){
      if(!tight)return I(tab[z].l[h],tab[z].h[l]);
      int t=max(h-1,0); I dx=I(max(0.,a.l))-ag[l],dy=I(max(0.,a.h))-ag[t];
      I hi=I(tab[z].h[l])+dx*slopes_hi[z][l];
      I lo=I(tab[z].l[t])+dy*slopes_lo[z][t]-errs[z][t];
      return I(max(tab[z].l[h],lo.l),min(tab[z].h[l],hi.h));};
    if(mode==0){I v=get(3)+get(4)-get(5);v.l=max(v.l,(I(0.029)*en(0.5*a)).l);return {get(0),v};}
    if(mode==1)return {get(1),get(2)};
    auto z=first_mode*en(2*a);
    return {get(1)-2*a*z,get(2)+.5*z};
}
struct Cell {I x,x2,ex; double h,m;int group;};
vector<Cell> grid(int scale){
    vector<Cell> v;
    for(double x=0;x<24;){
        double h=x<3 ? 1./scale : x<6 ? 4./scale : x<10 ? 16./scale : 64./scale;
        I t(x,x+h);
        int group=int(x*16); // kept for optional compression on [0,6]
        v.push_back({t,sq(t),en(sq(t)*.5),h,mid(t),group});x+=h;
    }return v;
}
