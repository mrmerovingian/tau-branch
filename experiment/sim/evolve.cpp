// Local characteristic evolution. No analytic radius bound enters this executable.
// g_2 = -2 exp(h) du dv, 8 pi G_N = Lambda = 1. Standard C++17, double precision.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <thread>
#include <vector>
using namespace std;
struct State { double r,h,f; };
inline State operator+(State a,State b){return {a.r+b.r,a.h+b.h,a.f+b.f};}
inline State operator-(State a,State b){return {a.r-b.r,a.h-b.h,a.f-b.f};}
inline State operator*(double k,State a){return {k*a.r,k*a.h,k*a.f};}
double sq(double a){return a*a;}
struct Draw {
    uint64_t s;
    double operator()(double a,double b) {
        uint64_t z=(s+=UINT64_C(0x9e3779b97f4a7c15));
        z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);
        z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);
        return a+(b-a)*((z^(z>>31))>>11)*0x1p-53;
    }
};
struct Data {
    int family;
    double a,p,d,V,A,mu,w,B,phase,pre;
    double flux(double u) const {
        if(family<0) return family==-1?0:sqrt(.5);
        double z=(u-mu)/w, q=pre*cos(3*u+phase);
        if(family==1) return q+A*exp(-.5*z*z);
        if(family==2) return q+A*z*exp(.5-.5*z*z);
        return q+.5*A*(1+tanh(z));
    }
    double other(double v) const {
        if(family<0) return family==-1?0:sqrt(.5);
        return B*cos(4*v/V+phase);
    }
};
Data make_data(uint64_t seed,int id){
    if(id==-1) return {-1,.7,.2,(.49/3-1)/.4,.2,0,0,0,0,0,0};
    if(id==-2) return {-2,1,-.5,.5,.2,0,0,0,0,0,0};
    Draw rng{seed ^ (UINT64_C(0x632be59bd9b4e019)*uint64_t(id+1))};
    int k=id%4;
    double start=rng(.38,1.04), a=start*rng(.17,.94);
    double excess=rng(-.15,.40), V=rng(.009,.060);
    double A=rng(.45,2.52),mu=rng(1.08,1.83),w=rng(.042,.16);
    if(k==1 || k==2){A=rng(.65,3.2);mu=rng(1.27,1.85);w=rng(.095,.32);}
    if(k==3){start=rng(.47,.84);a=rng(.048,.18);excess=rng(.001,.09);
             V=rng(.0008,.009);A=rng(1.05,2.00);mu=rng(1.10,1.70);w=rng(.029,.078);}
    // The reference integral of an unforced straight initial ray stratifies d only.
    // Neither the signs on the probe nor its endpoint radius are imposed.
    double d=(1-(a*a+a*start+start*start)/3+excess)/(2*a);
    return {k,a,start-a,d,V,A,mu,w,rng(.1,1.6),rng(0,6.283185307179586),rng(-.19,.19)};
}
// On each initial characteristic h=0. Integrate the null constraint and field (RK4).
// y.h temporarily stores the radial derivative.
State side(State y,double step,double g0,double gm,double g1){
    auto rhs=[](State z,double g)->State{return {z.h,-.5*z.r*g*g,g};};
    auto a=rhs(y,g0), b=rhs(y+(.5*step)*a,gm);
    auto c=rhs(y+(.5*step)*b,gm), d=rhs(y+step*c,g1);
    return y+(step/6)*(a+2*b+2*c+d);
}
// Return cell area times mixed derivative. du and dv are already in U and V.
inline State mixed(State y,State U,State V,double area){
    double r=y.r,inv=1/r, e=area*exp(y.h), k=U.r*V.r;
    return {(.5*e*(r*r-1)-k)*inv,(e+2*k)*inv*inv-U.f*V.f,-(U.r*V.f+V.r*U.f)*inv};
}
State cell(State l,State bottom,State left,double area){
    State U=bottom-l,V=left-l,mid=.5*(bottom+left);
    State a=mixed(mid,U,V,area);
    State b=mixed(mid+.25*a,U+.5*a,V+.5*a,area);
    return bottom+V+mixed(mid+.25*b,U+.5*b,V+.5*b,area);
}
struct Result {
    int id,ok=0;
    double b=0,x=0,G=0,J=0,K0=0,K1=0,ru=0,cu=0,cv=0,balance=0,geom=0,
           minimum=0,err_r=0,err_h=0,err_f=0,scat=0;
};
double constraint(State l,State m,State p,double step){
    double rr=(l.r-2*m.r+p.r)/sq(step);
    double hr=(p.h-l.h)*(p.r-l.r)/(4*sq(step));
    double phi=m.r*sq(p.f-l.f)/(8*sq(step));
    return (rr-hr+phi)/(1+abs(rr)+abs(hr)+phi);
}
Result run(Data d,int id,int n,const string &trace=""){
    Result o{id};
    const int nu=2*n,nv=n/4, probe=3*nv/4;
    const double du=(id<0?.6:2.)/nu, dv=d.V/nv;
    // Rolling rows with one extra cross-section for centred transverse derivatives.
    vector<State> old(nu+1),now(nu+1),ray(nu+1),prev(nu+1),next(nu+1),up(nu+1);
    State y{d.a,d.p,0},edge{d.a,d.d,0};
    old[0]={d.a,0,0};o.minimum=d.a;
    for(int i=1;i<=nu;i++){
        y=side(y,du,d.flux((i-1)*du),d.flux((i-.5)*du),d.flux(i*du));
        if(!(y.r>.01))return o;
        old[i]={y.r,0,y.f};o.minimum=min(o.minimum,y.r);
    }
    double su=0,sv=0;
    for(int j=1;j<=nv;j++){
        edge=side(edge,dv,d.other((j-1)*dv),d.other((j-.5)*dv),d.other(j*dv));
        now[0]={edge.r,0,edge.f};
        if(!(edge.r>.01))return o;
        o.minimum=min(o.minimum,edge.r);
        for(int i=1;i<=nu;i++){
            auto t=cell(old[i-1],old[i],now[i-1],du*dv);
            if(!(t.r>.01 && abs(t.h)<8 && isfinite(t.f)))return o;
            now[i]=t; o.minimum=min(o.minimum,t.r);
            if(i>=2) su+=sq(constraint(now[i-2],now[i-1],t,du));
            if(j>=2) sv+=sq(constraint(up[i],old[i],t,dv));
            if(id<0){
                double u=i*du,v=j*dv,q=u*v/6;
                State exact=id==-1?State{(.7*(1+q)+.2*u+d.d*v)/(1-q),-2*log(1-q),0}:
                    State{sqrt(2.)*sin(atan(1.)+(v-u)/2),0,(u+v)*sqrt(.5)};
                o.err_r=max(o.err_r,abs(exact.r-t.r));o.err_h=max(o.err_h,abs(exact.h-t.h));
                o.err_f=max(o.err_f,abs(exact.f-t.f));
            }
        }
        if(j==probe-1)prev=now;
        if(j==probe)ray=now;
        if(j==probe+1)next=now;
        up.swap(old); old.swap(now);
    }
    o.cu=sqrt(su/((nu-1)*nv)); o.cv=sqrt(sv/((nv-1)*nu));
    vector<double> c(nu+1),aff(nu+1);
    for(int i=0;i<=nu;i++){
        c[i]=exp(ray[i].h);
        if(i) aff[i]=aff[i-1]+.5*du*(c[i]+c[i-1]);
    }
    double P=aff[n],L=aff[nu]-P;
    o.x=P/(P+L);o.b=ray[nu].r;
    auto trans=[&](int i){return ray[i].r*(next[i].r-prev[i].r)/(dv*L);};
    o.K0=trans(n);o.K1=trans(nu);
    ofstream sample;
    if(!trace.empty()){sample.open(trace);sample<<setprecision(16)<<"u,t,r,c,phi,flux,K\n";}
    for(int i=0;i<=nu;i++){
        State g=i==nu?(.5/du)*(3*ray[i]-4*ray[i-1]+ray[i-2]):
            (i==0?(.5/du)*(4*ray[1]-3*ray[0]-ray[2]):(.5/du)*(ray[i+1]-ray[i-1]));
        double flux=sq(L*g.f/c[i]);
        if(i>=n){
            o.G=max(o.G,flux);
            o.J+=((i==n||i==nu)?.5:1.)*sq(ray[i].r)*c[i]*du/L;
            double r2=i==nu?(2*ray[i].r-5*ray[i-1].r+4*ray[i-2].r-ray[i-3].r)/sq(du):
                (ray[i-1].r-2*ray[i].r+ray[i+1].r)/sq(du);
            o.geom=max(o.geom,-2*sq(L/c[i])*(r2-g.r*g.h)/ray[i].r);
            if(i==nu)o.ru=g.r*L/c[i];
        }
        if(sample.is_open())sample<<i*du<<','<<(aff[i]-P)/L<<','<<ray[i].r<<','<<c[i]<<','<<ray[i].f<<','<<flux<<','<<trans(i)<<'\n';
    }
    o.balance=abs(o.J-(1+o.K1-o.K0));
    o.scat=ray[nu].f-ray[0].f-y.f;
    o.ok=1;
    return o;
}
int main(int argc,char**argv){
    if(argc<6){cerr<<"usage: evolve N threads seed COUNT|@ids.txt csv [trace.csv]\n";return 2;}
    int n=stoi(argv[1]), jobs=stoi(argv[2]); uint64_t seed=stoull(argv[3]);
    if(n<16 || n%16 || jobs<1)return 2;
    vector<int> ids;
    if(argv[4][0]=='@'){ifstream in(argv[4]+1);int id;while(in>>id)ids.push_back(id);}
    else for(int i=0;i<stoi(argv[4]);i++)ids.push_back(i);
    if(ids.empty()||(argc>6&&ids.size()!=1))return 2;
    vector<Result> results(ids.size());
    atomic<size_t> pos{0};
    auto worker=[&]{
        while(true){
            size_t i=pos.fetch_add(1);
            if(i>=ids.size())return;
            results[i]=run(make_data(seed,ids[i]),ids[i],n,argc>6?argv[6]:"");
        }
    };
    vector<thread> workers;
    for(int i=0;i<jobs;i++)workers.emplace_back(worker);
    for(auto &w:workers)w.join();
    ofstream out(argv[5]);
    out<<"id,ok,b,x,G,J,K0,K1,ru,cu,cv,balance,Ggeom,minr,err_r,err_h,err_phi,scatter\n"<<setprecision(13);
    for(auto &o: results)out<<o.id<<','<<o.ok<<','<<o.b<<','<<o.x<<','<<o.G<<','<<o.J<<','<<o.K0<<','<<o.K1<<','<<o.ru<<','<<o.cu<<','<<o.cv<<','<<o.balance<<','<<o.geom<<','<<o.minimum<<','<<o.err_r<<','<<o.err_h<<','<<o.err_f<<','<<o.scat<<'\n';
    out.close(); return out?0:1;
}
