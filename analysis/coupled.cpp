// Characteristic Einstein–matter solver. Equations, gauge and data in notes/coupled.md.
// Compile with c++ -O3 -std=c++17. No external libraries.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr double pi=3.14159265358979323846, k=2.13, chi=8*pi, d=.04, V0=1.48;
double amp, fluence, width, startV, h;
int N, M;
struct State { double r=0,s=0,p=0,w=0,x=0,q=0; };
State operator+(State a, State b) { return {a.r+b.r,a.s+b.s,a.p+b.p,a.w+b.w,a.x+b.x,a.q+b.q}; }
State operator*(double b, State a) { return {b*a.r,b*a.s,b*a.p,b*a.w,b*a.x,b*a.q}; }
State operator-(State a, State b) { return a+(-1)*b; }
using Row=vector<State>;
double sq(double x) { return x*x; }
double cube(double x) { return x*x*x; }
double A(double x) { return cbrt(1+x*x); }
double dx(double x) { return .75*sqrt(k)*A(x); } // d(tau/tau*) / dU or dV
double advanceX(double x, double step) {
    double a=dx(x),b=dx(x+step*a/2),c=dx(x+step*b/2),e=dx(x+step*c);
    return x+step*(a+2*b+2*c+e)/6;
}
double ramp(double z) { return sq(sq(z))*(35+z*(-84+z*(70-20*z))); }
struct Shell { double m, mx; };
Shell shell(double x) {
    double b=cube(x);
    if (b<=1-width) return {b,3*x*x};
    if (b>=1+width) return {1,0};
    double z=(b-1+width)/(2*width);
    return {b-2*width*sq(sq(z))*z*(7+z*(-14+z*(10-2.5*z))),3*x*x*(1-ramp(z))};
}
double incoming(double v) { // integral 4π J dV = fluence
    double duration=1.60-startV, z=(v-startV)/duration;
    return z<=0 || z>=1 ? 0 : fluence*(8./3/duration)*sq(sq(sin(pi*z)));
}
struct Pulse { double p,dp,ddp; };
Pulse signal(double u) {
    double z=u/d;
    if(abs(z)>=1) return {};
    double t=1/(1-z*z), p=amp*exp(1-t);
    return {p,-2*z*t*t*p/d,2*t*t*(2*t*t-6*t+3)*p/(d*d)};
}
double initialQ(double x, double r, double a) {
    return 2*k*(1-2*shell(x).m/cube(r))/(a*r*r);
}
// Integrate both initial constraints. z.r=r, z.s=derivative of r, z.x=tau/tau*. On U=-d also z.w=r_U.
State constraint(State z,double t,bool left) {
    double r=z.r, a=A(z.x), x=left?(t+d)/2:(V0-t)/2;
    double beta=sqrt(k)*z.x/(a*a);
    double H=initialQ(x,r,left?z.s-z.w:a)*shell(x).mx/2;
    auto f=left?Pulse{}:signal(t);
    double phi=f.p/r, dp=(f.dp-phi*z.s)/r;
    double dd=beta*z.s-r*a*a*H/8+chi/6*(phi*(f.ddp-beta*f.dp)-2*dp*f.dp);
    if(left) dd-=incoming(t)/r;
    double pr=-3*k*sq(shell(x).m/cube(r));
    double du=left?(-z.w*z.s+a*a/4*(r*r*(H/2-pr)-1))/r:0;
    return {z.s,dd,0,du,dx(z.x),0};
}
State edgeStep(State z, double t, bool left) {
    State a=constraint(z,t,left), b=constraint(z+(h/2)*a,t+h/2,left);
    State c=constraint(z+(h/2)*b,t+h/2,left), e=constraint(z+h*c,t+h,left);
    return z+(h/6)*(a+2*b+2*c+e);
}
State edge(State z,double t,bool left) {
    double a=A(z.x), x=left?(t+d)/2:(V0-t)/2;
    return {z.r,log(a),left?0:signal(t).p,1,x,initialQ(x,z.r,left?z.s-z.w:a)};
}
// First derivatives and midpoint interpolation in V, fourth order.
State first(const Row& y,int j) {
    if(j==0) return (1/(12*h))*((-25)*y[0]+48*y[1]-36*y[2]+16*y[3]-3*y[4]);
    if(j==1) return (1/(12*h))*((-3)*y[0]-10*y[1]+18*y[2]-6*y[3]+y[4]);
    if(j==M) return (1/(12*h))*(25*y[M]-48*y[M-1]+36*y[M-2]-16*y[M-3]+3*y[M-4]);
    if(j==M-1) return (1/(12*h))*(3*y[M]+10*y[M-1]-18*y[M-2]+6*y[M-3]-y[M-4]);
    return (1/(12*h))*(y[j-2]-y[j+2]+8*(y[j+1]-y[j-1]));
}
State upwind(const Row& y,int j, State central) {
    if(j<3 || j==M) return central;
    return (1/(12*h))*(3*y[j+1]+10*y[j]-18*y[j-1]+6*y[j-2]-y[j-3]);
}
struct Terms { double H, pr, transverse, curvature, dr, E, B, pm, normal; };
Terms medium(State y,State u,State v) {
    auto m=shell(y.x);
    double pr=-3*k*sq(m.m/cube(y.r)), pm=2*pr/m.m, H=y.q*m.mx*v.x;
    double normal=y.w*v.r-u.r, dr=y.w*v.r+u.r;
    if(m.mx!=0 && (normal<=0 || y.w<=0 || v.x<=0)) throw runtime_error("shell gauge breakdown");
    double pt=-2*pr+(m.mx==0?0:y.r*pm*y.w*m.mx*v.x/normal);
    double B=1-chi/6*sq(y.p/y.r);
    if(!(B>0 && y.r>0)) throw runtime_error("nonregular metric");
    return {H,pr,pt,H-2*pr-2*pt,dr,exp(2*y.s),B,pm,normal};
}
State mixed(State y,State u,State v) {
    auto t=medium(y,u,v);
    double r=y.r, a=t.E/4, rv=u.r*v.r;
    double ruv=(-rv+chi/6*u.p*v.p-a*t.B+a*r*r*(t.H/2-t.pr)
               -chi*t.E*t.curvature*sq(y.p)/144)/(r*t.B);
    return {ruv,t.E*t.curvature/8-(a+rv)/(r*r)-2*ruv/r,
            (ruv/r-t.E*t.curvature/24)*y.p};
}
// U method of lines. At each stage integrate the transverse ODE along the whole cone.
void rhs(const Row& y,Row& g,Row& v,double U, State bottom) {
    for(int j=0;j<=M;j++) v[j]=first(y,j);
    g[0]={bottom.s,sqrt(k)*bottom.x/(2*sq(A(bottom.x))),signal(U).dp};
    for(int j=0;j<M;j++) {
        State half=(.5)*(y[j]+y[j+1])+(h/8)*(v[j]-v[j+1]);
        State slope=(1.5/h)*(y[j+1]-y[j])-.25*(v[j]+v[j+1]);
        State a=mixed(y[j],g[j],v[j]), b=mixed(half,g[j]+(h/2)*a,slope);
        State c=mixed(half,g[j]+(h/2)*b,slope), e=mixed(y[j+1],g[j]+h*c,v[j+1]);
        g[j+1]=g[j]+(h/6)*(a+2*b+2*c+e);
    }
    for(int j=1;j<=M;j++) {
        State a=y[j];
        if(a.x>=1.18) continue; // only auxiliary labels are tapered outside the material
        auto t=medium(a,g[j],v[j]);
        State dv=upwind(y,j,v[j]);
        double cut=a.x<1.08?1:1-ramp((a.x-1.08)/.10);
        g[j].x=-cut*a.w*dv.x;
        g[j].w=cut*a.w*(2*(g[j].s-a.w*v[j].s)-dv.w);
        g[j].q=-cut*(a.w*dv.q+2*a.q*(a.w*v[j].s+t.dr/a.r)
              +(a.x<1.08 ? 2*t.pm*a.w*t.dr/t.normal : 0));
    }
}
State interpolate(const Row& y,int j,double t) {
    return (-t*(t-1)*(t-2)/6)*y[j-1]+((t+1)*(t-1)*(t-2)/2)*y[j]
          -((t+1)*t*(t-2)/2)*y[j+1]+((t+1)*t*(t-1)/6)*y[j+2];
}
// Monitor both unused Einstein constraints. At fixed V the last term contains no incident dust.
double residual(State a,State b,State c,double J,double H) {
    double phi=a.p/a.r;
    return c.r-2*b.s*b.r-chi/6*phi*(c.p-2*b.s*b.p)
          +chi/3*(b.p-phi*b.r)*b.p/a.r+J/a.r+a.r*H/8;
}
int main(int argc,char**argv) try {
    if(argc!=7) return 1;
    N=atoi(argv[1]); amp=atof(argv[2]); fluence=atof(argv[3]);
    width=atof(argv[4]); startV=atof(argv[5]); h=2*d/N;
    M=lround((atof(argv[6])-V0)/h);
    if(N<16 || M<4*N || N%2 || width<=0 || width>.2 || startV<V0 || startV>=1.6 || fluence<0) return 1;
    Row y(M+1),v(M+1),a(M+1),b(M+1),c(M+1),e(M+1),mid(M+1);
    double X=0;
    for(int i=0;i<4096;i++) X=advanceX(X,(V0-d)/4096);
    double a0=A(X),x0=(V0+d)/2,beta=sqrt(k)*X/sq(a0);
    State left={a0*x0,a0*(x0*beta+1)/2,0,a0*(x0*beta-1)/2,X};
    State bottom={a0*x0,a0*(x0*beta-1)/2,0,0,X};
    for(int j=0;j<=M;j++) {
        y[j]=edge(left,V0+j*h,true);
        if(!(left.r>.6)) throw runtime_error("end cone sooner");
        left=edgeStep(left,V0+j*h,true);
    }
    vector<Row> past(5,Row(M+1));
    cout<<setprecision(16)<<"U,V4,psi4,clock_rate,F4,Vexit,r_exit,psi_mid,r_mid,H_mid,"
       "max_CV,max_CU,min_rV,min_H,r_end,rU_end,rV_end,B_min,M_ext,K_int,w_mid,x_mid\n";
    for(int i=0;i<=N;i++) {
        double U=-d+i*h;
        y[0]=edge(bottom,U,false);
        rhs(y,a,v,U,bottom);
        past[i%5]=y;
        double cv=0,cu=0,minRV=1e9,minH=1e9,minB=1, mass=0, integral=0;
        double V4=0,p4=0,clock=0,F4=0,Vex=0,rex=0;
        for(int j=0;j<=M;j++) {
            auto t=medium(y[j],a[j],v[j]);
            double r=y[j].r;
            minRV=min(minRV,v[j].r); minB=min(minB,t.B);
            if(shell(y[j].x).mx>0) minH=min(minH,t.H);
            if(j==M) mass=.5*r*(1+4*a[j].r*v[j].r/t.E)+.5*k/cube(r);
            if(j>=2 && j+2<=M && r<4.01) {
                State dvv=(1/(12*h*h))*(16*((y[j-1]-y[j])+(y[j+1]-y[j]))-(y[j-2]-y[j])-(y[j+2]-y[j]));
                cv=max(cv,abs(residual(y[j],v[j],dvv,incoming(V0+j*h),t.E*t.H/y[j].w)));
                if(i>=4) {
                    int l=(i-2)%5;
                    State z=past[l][j],v0=first(past[l],j);
                    State uu=(1/(12*h))*(past[(i-4)%5][j]-y[j]+8*(past[(i-1)%5][j]-past[(i-3)%5][j]));
                    State duu=(1/(12*h*h))*(16*((past[(i-1)%5][j]-z)+(past[(i-3)%5][j]-z))-(past[(i-4)%5][j]-z)-(y[j]-z));
                    double H=z.q*shell(z.x).mx*v0.x;
                    cu=max(cu,abs(residual(z,uu,duu,0,exp(2*z.s)*H*z.w)));
                }
            }
            if(j<M-1 && j>0 && ((Vex==0 && y[j].x<1 && y[j+1].x>=1) ||
                                (V4==0 && r<4 && y[j+1].r>=4))) {
                bool at4=(r<4 && y[j+1].r>=4);
                double lo=0,hi=1;
                for(int q=0;q<40;q++){
                    double f=(lo+hi)/2;
                    State z=interpolate(y,j,f);
                    if(at4?z.r<4:z.x<1) lo=f; else hi=f;
                }
                double f=(lo+hi)/2;
                State z=interpolate(y,j,f),zu=interpolate(a,j,f),zv=interpolate(v,j,f);
                if(at4) {
                    V4=V0+(j+f)*h; p4=z.p;
                    F4=-4*zu.r*zv.r/exp(2*z.s);
                    if(zu.r<0 && zv.r>0) clock=exp(z.s)*sqrt(-zu.r/zv.r);
                } else { Vex=V0+(j+f)*h; rex=z.r; }
            }
            integral+=h*abs(mixed(y[j],a[j],v[j]).r/r-t.E*t.curvature/24);
        }
        int j=lround((1.76-V0)/h);
        double H=y[j].q*shell(y[j].x).mx*v[j].x;
        cout<<U<<','<<V4<<','<<p4<<','<<clock<<','<<F4<<','<<Vex<<','<<rex<<','<<y[j].p<<','
            <<y[j].r<<','<<H<<','<<cv<<','<<cu<<','<<minRV<<','<<minH<<','<<y[M].r<<','
            <<a[M].r<<','<<v[M].r<<','<<minB<<','<<mass<<','<<integral<<','<<y[j].w<<','<<y[j].x<<'\n';
        if(i==N) break;
        // RK4 also on the constrained lower edge, at matching stage times.
        State ba=constraint(bottom,U,false), zb=bottom+(h/2)*ba;
        State bb=constraint(zb,U+h/2,false), zc=bottom+(h/2)*bb;
        State bc=constraint(zc,U+h/2,false), ze=bottom+h*bc;
        State be=constraint(ze,U+h,false);
        auto stage=[&](Row& src,Row& dest,State z,double l) {
            for(int j=1;j<=M;j++) mid[j]=y[j]+l*src[j];
            mid[0]=edge(z,U+l,false);
            rhs(mid,dest,v,U+l,z);
        };
        stage(a,b,zb,h/2); stage(b,c,zc,h/2); stage(c,e,ze,h);
        for(int j=1;j<=M;j++) y[j]=y[j]+(h/6)*(a[j]+2*b[j]+2*c[j]+e[j]);
        bottom=bottom+(h/6)*(ba+2*bb+2*bc+be);
    }
}
catch(const exception& ex) {
    cerr<<ex.what()<<'\n';
    return 2;
}
