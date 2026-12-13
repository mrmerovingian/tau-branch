// Spherical Einstein–matter evolution in proper time. See notes/transit.md.
// c++ -std=c++17 -O3 analysis/transit.cpp -o transit
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr double pi=3.14159265358979323846, chi=8*pi, k=2.13, delta=.04;
double amp, sign_bit, dose, duration, step, etaJoin=.86;
int N;
bool emptyExterior=false,exteriorOnly=false;
double detach=1.46;
inline double sq(double x){return x*x;}
inline double cube(double x){return x*x*x;}
inline double scale(double x){return cbrt(1+x*x);}
inline double dx(double x){return 1.5*sqrt(k)*scale(x);}
double background(double x, double h) {
    double a=dx(x), b=dx(x+h*a/2), c=dx(x+h*b/2), e=dx(x+h*c);
    return x+h*(a+2*b+2*c+e)/6;
}
// Optional parent-time luminosity mapped to V, including the limiting ray.
// Outside the mapped interval the imposed null dust is zero.
vector<double> labels, luminosity;
void readProfile(const char* name) {
    ifstream input(name);
    double v,w;
    while(input>>v>>w){
        if(!isfinite(v+w) || w<0 || (!labels.empty() && v<=labels.back()))
            throw runtime_error("invalid illumination");
        labels.push_back(v);luminosity.push_back(w);
    }
    if(!input.eof() || labels.size()<3 || luminosity.front()!=0 || luminosity.back()!=0)
        throw runtime_error("incomplete illumination");
}
double W(double v) {
    if(!labels.empty()){
        if(v<=labels.front() || v>=labels.back()) return 0;
        auto i=lower_bound(labels.begin(),labels.end(),v)-labels.begin();
        double t=(v-labels[i-1])/(labels[i]-labels[i-1]);
        return luminosity[i-1]*(1-t)+luminosity[i]*t;
    }
    if(v<1.60-duration || v>1.60) return 0;
    return dose*8/(3*duration)*sq(sq(sin(pi*(1.60-v)/duration)));
}
// The only dependence on the input bit in the equations.
double drive(double eta) {
    double z=(eta+1)/delta;
    if(abs(z)>=1) return 0;
    double t=1/(1-z*z);
    return 4*sign_bit*z*t*t*exp(1-t)/delta;
}
// A=r/a, L radial metric, h=r_t/r, l=L_t/L, K=2m/r^3, Z matter correction.
// f=phi/alpha, in,out=(phi_t +/- D phi)/alpha. v labels incoming light.
struct Cell {
    double A,L,h,l,K,Z,f,in,out,v;
};
Cell advanceCell(Cell a,double b,Cell c){
    return {a.A+b*c.A,a.L+b*c.L,a.h+b*c.h,a.l+b*c.l,a.K+b*c.K,a.Z+b*c.Z,
            a.f+b*c.f,a.in+b*c.in,a.out+b*c.out,a.v+b*c.v};
}
using Grid=vector<Cell>;
double radius(const Cell& z,double a){return z.A*a;}
double gammaR(const Cell& z,double a){
    return sqrt(1+sq(radius(z,a))*(sq(z.h)-z.K));
}
double piF(const Cell& z){return .5*(z.in+z.out);}
double grad(const Cell& z){return .5*(z.in-z.out);}
struct Slice {
    Grid inner,outer;
    Slice(): inner(N+1) {}
};
void boundary(Slice& y,double eta,double x) {
    if(exteriorOnly){
        // No outgoing radiation prescribed from the removed ball. This edge
        // must remain outside the detector's past domain of dependence.
        auto& a=y.outer[0];
        a.out=(gammaR(a,1)/a.A-a.h)*a.f;
        return;
    }
    auto& z=y.inner[N];
    y.inner[0].out=y.inner[0].in;
    if(y.outer.empty()){
        z.in=drive(eta)/(scale(x)*z.A)-(z.h+gammaR(z,1)/z.A)*z.f;
    } else {
        auto& a=y.outer[0];
        z.in=a.in;
        a.f=z.f; a.out=z.out;
        a.A=z.A; a.h=z.h; a.K=z.K;
    }
}
// Two one-sided interface values for L and l. The exterior geodesic chart is
// opened only on the expanding branch. No field is supplied at the outer edge.
void attach(Slice& y) {
    Cell z=y.inner[N];
    double R=z.A,g=gammaR(z,1), mass=.5*(z.K*cube(R)+k/cube(R));
    if(!(g>0 && z.h>0 && g>R*z.h && R<4)) throw runtime_error("no expanding exterior chart");
    const double slope=2.;
    double edge=labels.empty()?5.6:5.4;
    int n=ceil((edge-R)*N/slope);
    y.outer.resize(n+1);
    for(int j=0;j<=n;j++){
        double a=1.+double(j)/N,r=R+slope*(a-1),K=(2*mass-k/cube(r))/cube(r);
        double speed=sqrt(g*g-1+K*r*r);
        if(!(speed>0)) throw runtime_error("geodesic chart ends");
        double l=(-mass/sq(r)+2*k/(sq(r)*cube(r)))/speed;
        // Outgoing continuation of the tiny precursor and its normal derivative.
        double u=(r-R)/.16;
        double psi=(R*z.f+(r-R)*(z.f+R*grad(z)/g))*exp(-u*u);
        double normal=((g*z.f+R*grad(z))*exp(-u*u)-2*u*g*psi/.16)/r-g*psi/sq(r);
        if(emptyExterior) { psi=0;normal=0; }
        double f=psi/r, in=-(speed+g)*f/r;
        y.outer[j]={r/a,slope/g,speed/r,l,K,0,f,in,in-2*normal,0};
    }
}
// Difference in the direction of incidence, parity continuation at the axis.
template<double Cell::*P, int dir>
inline double deriv(const Grid& y,int i,bool core) {
    int m=int(y.size())-1;
    auto at=[&](int j) {
        if(j<0 && core) {
            if constexpr(P==&Cell::in) return y[-j].out;
            if constexpr(P==&Cell::out) return y[-j].in;
        }
        return y[j].*P;
    };
    if(i==0 && !core) return (N/12.)*(-25*at(0)+48*at(1)-36*at(2)+16*at(3)-3*at(4));
    if(i==m) return (N/12.)*(25*at(m)-48*at(m-1)+36*at(m-2)-16*at(m-3)+3*at(m-4));
    if((core || i>=5) && i+5<=m)
        return (dir*N/840.)*(-5*at(i-3*dir)+60*at(i-2*dir)-420*at(i-dir)-378*at(i)
           +1050*at(i+dir)-420*at(i+2*dir)+140*at(i+3*dir)-30*at(i+4*dir)+3*at(i+5*dir));
    if((core || i>=3) && i+3<=m)
        return (dir*N/12.)*(-3*at(i-dir)-10*at(i)+18*at(i+dir)-6*at(i+2*dir)+at(i+3*dir));
    if(i==1 && !core) return (N/12.)*(-3*at(0)-10*at(1)+18*at(2)-6*at(3)+at(4));
    if(i==m-1) return (N/12.)*(3*at(m)+10*at(m-1)-18*at(m-2)+6*at(m-3)-at(m-4));
    return (N/12.)*(at(i-2)-at(i+2)+8*(at(i+1)-at(i-1)));
}
struct Stress { double E,j,P,T,trace,q; };
Stress stress(Cell z,double a,bool core,double dp,double df,double Vt) {
    double r=z.A*a, G=gammaR(z,a), h=z.h,l=z.l;
    double p=-3*k/sq(cube(core?z.A:r));
    double pt=p*(core?3*z.A/(z.L*G)-2:-2.);
    double q=core?(z.Z+k*(1-2/cube(z.A)))/G:0;
    double rho=3*q/(z.L*sq(z.A))-p,R=rho-p-2*pt;
    double f=z.f,u=piF(z),v=grad(z),gvr=a==0?df:G*v/r;
    double c=chi*amp*amp,B=1-c*f*f/6;
    double rad=core && a>0?2*W(z.v)*sq(Vt/r):0;
    double E=.5*u*u+v*v/6+f*((l+2*h)*u-df-2*gvr)/3;
    double j=(2*u*v-f*(dp-l*v))/3;
    double P=u*u/6+.5*v*v+R*f*f/18-f*(df-l*u)/3;
    double T=(u*u-v*v)/6+R*f*f/18-f*(gvr-h*u)/3;
    return {(rho+c*E+rad)/B,(c*j+rad)/B,(p+c*P+rad)/B,(pt+c*T)/B,R,q};
}
struct Monitor {double maxR=0,maxH=0,maxK=0,maxF=0,minG=10,minL=10,minB=1;};
void rates(const Grid& y,Grid& g,bool core,double factor,Monitor *check) {
    int m=int(y.size())-1;
    double j1=0,j2=0;
    for(int i=m;i>=0;--i){
        const Cell& z=y[i];
        double a=(core?0.:1.)+double(i)/N, r=a*z.A, G=gammaR(z,a);
        if(!(z.L>0 && G>0 && z.A>0 && isfinite(z.in))) throw runtime_error("singular chart at "+to_string(a));
        double di=deriv<&Cell::in,1>(y,i,core)/z.L, dout=deriv<&Cell::out,-1>(y,i,core)/z.L;
        double Vt=core?(i==N?1/z.A:deriv<&Cell::v,1>(y,i,false)/z.L):0;
        double dp=.5*(di+dout), df=.5*(di-dout);
        auto t=stress(z,a,core,dp,df,Vt);
        double u=piF(z),v=grad(z);
        double regular=2*(i==0 && core?df:G*v/r);
        double source=regular-2*z.h*u-t.trace*z.f/6;
        double jr=a==0?(4*j1-j2)/3:t.j/r;
        if(i==1) j1=jr;
        if(i==2) j2=jr;
        Cell rate={z.A*z.h,z.L*z.l,-sq(z.h)-.5*(z.K+t.P),
                   -sq(z.l)+z.K+.5*(t.P-t.E)-t.T,
                   -z.h*(3*z.K+t.P)+G*jr,-.5*t.q*r*t.j,
                   u,di+source-z.l*z.in,-dout+source-z.l*z.out,Vt};
        if(core && i==0) { rate.L=rate.A;rate.l=rate.h;rate.out=rate.in; }
        if(!core && i==m) rate.in=0;
        g[i]=advanceCell({},factor,rate);
        if(check) {
            check->minG=min(check->minG,G);
            check->minL=min(check->minL,z.L);
            check->minB=min(check->minB,1-chi*sq(amp*z.f)/6);
            if(i>=3 && i+3<=m) {
                auto D=[&](double Cell::*p){return (N/(12*z.L))*((y[i-2].*p-y[i+2].*p)+8*(y[i+1].*p-y[i-1].*p));};
                check->maxR=max(check->maxR,abs(z.A/z.L+a*D(&Cell::A)-G));
                check->maxH=max(check->maxH,abs(r*D(&Cell::h)-(z.l-z.h)*G+r*t.j/2));
                check->maxK=max(check->maxK,abs(r*D(&Cell::K)-(t.E-3*z.K)*G+r*z.h*t.j));
                check->maxF=max(check->maxF,abs(r*(D(&Cell::f)-v)));
            }
        }
    }
}
void rhs(Slice& y,Slice& g,double eta,double x,Monitor* chk=nullptr) {
    boundary(y,eta,x);
    if(!exteriorOnly) rates(y.inner,g.inner,true,scale(x),chk);
    if(!y.outer.empty()) rates(y.outer,g.outer,false,scale(x),chk);
}
void add(Slice& dest,const Slice& y,double l,const Slice& g) {
    for(size_t i=0;i<y.inner.size();i++) dest.inner[i]=advanceCell(y.inner[i],l,g.inner[i]);
    for(size_t i=0;i<y.outer.size();i++) dest.outer[i]=advanceCell(y.outer[i],l,g.outer[i]);
}
struct Work {Slice a,b,c,e,tmp; void prepare(size_t n){
    for(auto g:{&a,&b,&c,&e,&tmp}) g->outer.resize(n);
}};
void evolve(Slice& y,Work& work,double eta,double& x,Monitor* check) {
    auto& a=work.a;auto& b=work.b;auto& c=work.c;auto& e=work.e;auto& tmp=work.tmp;
    double mid=background(x,step/2),next=background(x,step);
    rhs(y,a,eta,x,check);
    add(tmp,y,step/2,a);rhs(tmp,b,eta+step/2,mid);
    add(tmp,y,step/2,b);rhs(tmp,c,eta+step/2,mid);
    add(tmp,y,step,c);rhs(tmp,e,eta+step,next);
    add(y,y,step/6,a);add(y,y,step/3,b);add(y,y,step/3,c);add(y,y,step/6,e);
    x=next;
    boundary(y,eta+step,x);
}
struct Reading {double field,rate,F;};
Reading readout(const Grid& y) {
    auto r=[&](int i){return (1.+double(i)/N)*y[i].A;};
    int lo=0,hi=int(y.size())-1;
    if(!(r(lo)<4 && r(hi)>4)) throw runtime_error("no detector");
    while(hi-lo>1){int j=(lo+hi)/2;if(r(j)<4)lo=j;else hi=j;}
    if(lo<1 || hi+1>=int(y.size())) throw runtime_error("detector edge");
    Cell z={};
    for(int i=lo-1;i<=hi+1;i++){
        double w=1;
        for(int j=lo-1;j<=hi+1;j++) if(i!=j) w*=(4-r(j))/(r(i)-r(j));
        z=advanceCell(z,w,y[i]);
    }
    double F=1-16*z.K;
    if(!(F>0)) throw runtime_error("non-timelike detector");
    return {4*z.f,sqrt(F/(F+16*sq(z.h))),F};
}
// Optional plot samples. r/R_b = i/100, signed field quantized at 1/120.
// Store only the interval between the first and last nonzero radial sample.
void mapRow(const Slice& y) {
    int lo=401,hi=-1,code[401]={};
    auto sample=[&](const Grid& z,bool core) {
        double a=core?0:1, r0=a*z[0].A, f0=z[0].f;
        int i=ceil(100*r0);
        for(int j=1;j<int(z.size()) && i<=400;j++){
            double r=(a+double(j)/N)*z[j].A;
            if(!(r>r0)) throw runtime_error("non-monotone radial shell");
            while(i<=400 && i<=100*r) {
                double at=.01*i, f=f0+(z[j].f-f0)*((at-r0)/(r-r0));
                int v=clamp(int(round(120*at*f)),-127,127);
                if(v){lo=min(lo,i);hi=max(hi,i);}
                code[i++]=v+128;
            }
            r0=r;f0=z[j].f;
        }
    };
    sample(y.inner,true);
    if(!y.outer.empty()) sample(y.outer,false);
    cout<<lo<<':';
    const char* digits="0123456789abcdef";
    for(int i=lo;i<=hi;i++) cout<<digits[code[i]/16]<<digits[code[i]%16];
}
double front(const Grid& y){
    if(!dose) return -1;
    double t=1.60-.5*duration;
    if(y[N].v<t || y[0].v>t) return -1;
    int i=0,j=N;
    while(j-i>1){
        int t0=(i+j)/2;
        if(y[t0].v<t)i=t0; else j=t0;
    }
    return (i*y[i].A+(j*y[j].A-i*y[i].A)*(t-y[i].v)/(y[j].v-y[i].v))/N;
}

#ifndef TAU_CORE_ONLY
int main(int argc,char**argv) try {
    if(argc<6) return 1;
    N=atoi(argv[1]);sign_bit=atof(argv[2]);amp=atof(argv[3]);dose=atof(argv[4]);duration=atof(argv[5]);
    if(argc>6) etaJoin=atof(argv[6]);
    emptyExterior=argc>7 && atoi(argv[7]);
    bool maps=argc>8 && atoi(argv[8]);
    const bool extract=argc>9 && string(argv[9])=="surface";
    if(argc>9 && !extract)readProfile(argv[9]);
    if(argc>10)detach=atof(argv[10]);
    if(N<100 || N%100 || duration<=0 || duration>.1 || dose<0) return 1;
    step=1./(4*N);
    Slice y;Work work;
    double x=0;
    int begin=-round(1.10/step),end=round((labels.empty()?1.46:1.56)/step),join=round(etaJoin/step);
    if(extract)end=round(-.59/step);
    for(int i=0;i>begin;i--) x=background(x,-step);
    double A=scale(x),H=sqrt(k)*x/cube(A);
    for(int i=0;i<=N;i++) y.inner[i]={A,A,H,H,H*H,0,0,0,0,double(i)/N+begin*step};
    if(extract)cout<<setprecision(17)<<"eta,psi\n";
    else cout<<setprecision(14)<<"eta,t,As,hs,gs,vs,A0,h0,phi0,pi0,inner,outer,T,Y,F4,cR,ch,cK,cf,minG,minL,minB,front,cone,map\n";
    double clock=0,prev=0,distance=0,edge=0;
    for(int i=begin;i<=end;i++){
        double eta=i*step;
        if(i==0) for(auto& z:y.inner) z.v+=1-y.inner[N].v;
        if(i==join) {attach(y); work.prepare(y.outer.size());}
        auto& s=y.inner[N];auto& center=y.inner[0];
        if(!labels.empty() && center.v>=labels.front())throw runtime_error("dust reaches axis");
        Reading rd={};
        if(i>=join) {
            rd=readout(y.outer);
            if(i>join) clock+=(prev+scale(x)*rd.rate)*step/2;
            prev=scale(x)*rd.rate;
        }
        if(extract){
            cout<<eta<<','<<s.A*s.f<<'\n';
            if(i<end)evolve(y,work,eta,x,nullptr);
            continue;
        }
        bool sample=(i%max(1,N/400)==0 || i>=join);
        Monitor mon;
        if(sample){
            rhs(y,work.a,eta,x,&mon);
            cout<<eta<<','<<x/(1.5*sqrt(k))<<','<<s.A<<','<<s.h<<','<<gammaR(s,1)<<','<<s.v<<','
                <<center.A<<','<<center.h<<','<<center.f<<','<<piF(center)<<','
                <<.5*y.inner[N/2].A*y.inner[N/2].f<<','<<s.A*s.f<<','<<clock<<','<<rd.field<<','<<rd.F<<','
                <<mon.maxR<<','<<mon.maxH<<','<<mon.maxK<<','<<mon.maxF<<','<<mon.minG<<','<<mon.minL<<','<<mon.minB<<','<<front(y.inner)<<','<<edge+distance<<',';
            if(maps && i%(N/100)==0) mapRow(y);
            cout<<'\n';
        }
        if(i<end && !labels.empty() && i>=round(detach/step)){
            if(!exteriorOnly){
                exteriorOnly=true;
                edge=s.A;
                for(auto g:{&work.a,&work.b,&work.c,&work.e})fill(g->inner.begin(),g->inner.end(),Cell{});
            }
            // Integrated envelope for every outgoing light ray from the cut.
            double vmax=0;
            for(size_t j=0;j<y.outer.size();j++){
                auto& z=y.outer[j];double a=1.+double(j)/N;
                vmax=max(vmax,radius(z,a)*z.h+gammaR(z,a));
            }
            distance+=step*scale(x)*vmax;
            if(edge+distance>=3.95)throw runtime_error("detector too near excision");
        }
        if(i<end) evolve(y,work,eta,x,nullptr);
    }
} catch(const exception& ex) { cerr<<ex.what()<<'\n';return 2; }
#endif
