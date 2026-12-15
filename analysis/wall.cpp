// Two spherical Einstein scalar fields in conformal radial gauge.
// Run via analysis/wall.py. Equations and physical domain in notes/wall.md.
// x is proper distance on the initial slice. Positive time points to the past.
// A,B = R_t ± R_x; C,D = sigma_t ± sigma_x; P,Q = Y_t ± Y_x;
// F,G = chi_t ± chi_x. R_t and Y_t refer to reversed conformal time.
#include <cmath>
#include <array>
#include <vector>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <cstdlib>
using namespace std;
enum {R,S,Y,A,B,C,D,P,Q,F,G,N};
using Row=array<double,N>;
using Grid=vector<Row>;
constexpr double r0=.8960743694642785,H0=-.19585723871311234;
const double rb=sin(1.20)/r0,e=r0*r0+H0*H0,k0=sqrt(.02)*pow(r0,3),V0=3*e-.5*k0*k0;
double delta,beta,amplitude;
struct Step {
    double z,d;
    Step(double x){
        if (x<=.001){z=d=0;return;}
        if (x>=.999){z=1;d=0;return;}
        double a=1/x,b=1/(1-x),t=exp(-abs(a-b));
        z=x>.5?1/(1+t):t/(1+t);
        d=t*(a*a+b*b)/((1+t)*(1+t));
    }
};
struct Pot{
    double v,d;
    Pot(double Y){
        double w=Y/delta;
        if(w<.25){v=V0;d=0;return;}
        if(w>1.75){v=beta*V0;d=0;return;}
        Step a(1.5-2*w),b(2*w-2.5);
        v=V0*(a.z+beta*b.z);d=2*V0/delta*(-a.d+beta*b.d);
    }
};
struct Slice{
    double H,Hr,h,y,yx,rx,mx;
    Slice(double r,double m){
        double q=r/rb;
        Step u((1.009-q)/.009),p((q-1.01)/.01);
        H=u.z*H0;Hr=H-H0*q*u.d/.009;
        h=u.z*k0;y=delta*p.z;
        rx=sqrt(1+(r*H)*(r*H)-m/r);
        yx=delta*p.d*rx/(.01*rb);
        mx=rx*r*r*(.5*(h*h+yx*yx)+Pot(y).v);
    }
};
double bump(double z){return Step(4*z).z*Step(4-4*z).z;}
Row initial(double x,double r,double m){
    if(x<0){r=sin(1.2+x*r0)/r0;m=e*r*r*r;}
    Slice o(r,m);
    double ph=1.2+x*r0;
    double f=x>=0?0:amplitude*pow(sin(1.13)/sin(ph),2)*(bump((1.13-ph)*512)-bump((ph-1.13)*512-1));
    double h=sqrt(o.h*o.h-f*f);
    return {r,0,o.y,-r*o.H+o.rx,-r*o.H-o.rx,-o.Hr,-o.Hr,h+o.yx,h-o.yx,-f,-f};
}
void fillgrid(Grid& a,int l,double dx){
    double r=rb,m=e*rb*rb*rb;
    for(int j=min(l,0);j<(int)a.size();j++){
        if (j>=0) a[j]=initial((j-l)*dx,r,m);
        if(j<l)continue;
        Slice b(r,m),c(r+b.rx*dx/2,m+b.mx*dx/2),d(r+c.rx*dx/2,m+c.mx*dx/2),f(r+d.rx*dx,m+d.mx*dx);
        r+=dx*(b.rx+2*c.rx+2*d.rx+f.rx)/6;
        m+=dx*(b.mx+2*c.mx+2*d.mx+f.mx)/6;
    }
}
inline Row terms(const Row& v){
    double a=v[A],b=v[B],p=v[P],q=v[Q],r=v[R],g=exp(2*v[S]);
    Pot pot(v[Y]);
    double f=(a*b+g)/r;
    double dr=-f+g*r*pot.v;
    double ds=f/r-.5*(p*q+v[F]*v[G]);
    double dy=-(a*q+b*p)/r-g*pot.d;
    double dc=-(a*v[G]+b*v[F])/r;
    return {.5*(a+b),.5*(v[C]+v[D]),.5*(p+q),dr,dr,ds,ds,dy,dy,dc,dc};
}
inline double grad(const Row* u,int k){
    return .75*(u[1][k]-u[-1][k])-.15*(u[2][k]-u[-2][k])+(u[3][k]-u[-3][k])/60;
}
inline double filter(const Row* u,int k){
    return (u[3][k]+u[-3][k]-6*(u[2][k]+u[-2][k])+15*(u[1][k]+u[-1][k])-20*u[0][k])*(.3/64);
}
// RK4 with centred sixth-order space derivative and Kreiss-Oliger dissipation.
// End cells are a numerical buffer, never the simulated exterior.
void rk(Grid& U,Grid& W,Grid& T,Grid& K,double h,double dt,int l,int r){
    double k=dt/h;
    for(int stage=0;stage<4;stage++){
        auto& a=stage==0?U:stage==2?T:W;
        auto& y=stage==1?T:W;
        for(int i=l+3+3*stage;i<=r-3-3*stage;i++){
            Row b=terms(a[i]);
            for(int j=0;j<N;j++){
                double z=dt*b[j];
                if(j>=A)z+=k*((j%2?1:-1)*grad(&a[i],j)+filter(&a[i],j));
                if(stage==0)K[i][j]=z;
                else if(stage<3)K[i][j]+=2*z;
                if(stage<3)y[i][j]=U[i][j]+(stage==2?1:.5)*z;
                else U[i][j]+=(K[i][j]+z)/6;
            }
        }
    }
}
// Null Einstein residuals and first order compatibility, independent of evolution equations.
struct Diag{
    double co,yp,hp,hm,cin,cout,cons,ric;
    Diag(const Row* u,double dx){
        auto& v=*u;
        auto f=terms(v);
        double r=v[R],g=exp(-v[S]);
        hp=g*v[A];hm=g*v[B];co=1+hp*hm;
        yp=v[Y]/delta;ric=4*Pot(v[Y]).v-g*g*(v[P]*v[Q]+v[F]*v[G]);
        cin=g*g*(f[A]+2*grad(u,A)/dx-2*v[C]*v[A]+.5*r*(v[P]*v[P]+v[F]*v[F]));
        cout=g*g*(f[B]-2*grad(u,B)/dx-2*v[D]*v[B]+.5*r*(v[Q]*v[Q]+v[G]*v[G]));
        cons=max({abs(grad(u,R)/dx-.5*(v[A]-v[B])),abs(grad(u,S)/dx-.5*(v[C]-v[D])),abs(grad(u,Y)/dx-.5*(v[P]-v[Q]))});
    }
};
int main(int argc,char** argv){
    // density, branch (0: thin, 1: wide), amplitude, additional buffer, CFL,
    // profile stride; stdout = profiles, stderr = convergence diagnostics.
    if(argc!=7)return 2;
    const int n=atoi(argv[1]),wide=atoi(argv[2]),stride=atoi(argv[6]);
    amplitude=atof(argv[3]);beta=1;
    const double extra=atof(argv[4]),cfl=atof(argv[5]);
    if(n<1000||cfl<=0||cfl>.65||extra<0||extra>.1||abs(amplitude)>.05)return 2;
    double tmax=wide?.38:.0001,dx=1./n;
    delta=wide?.09:.0001;
    int updates=wide?190:20;
    int rounds=ceil(tmax/(dx*cfl*updates)-1.e-8);
    double dt=tmax/(rounds*updates);
    int L=lround(n*(wide?.87+extra:-.049+extra));
    int Rend=lround(n*(wide?.91+extra:.060+extra));
    const int NN=L+Rend+1;
    Grid U(NN),W(U),T(U),K(U);
    fillgrid(U,L,dx);
    cout<<setprecision(13);cerr<<setprecision(15);
    for(int j=0;j<=updates;j++){
        double t=tmax*j/updates;
        double maxco=-1,miny=2,maxy=-1,minA=5,maxB=-5,ce=0,de=0,peak=0,maxric=0;
        double ci=0,cv=0;
        int first=L+lround(n*(wide?-.39:.052)),last=L+lround(n*(wide?.45:.057));
        int test=L+lround(n*(wide?-.270:.054));
        if(first<12||last>NN-13)return 3;
        for(int i=first;i<=last;i++){
            Diag d(&U[i],dx);
            if(!isfinite(d.co)||!isfinite(d.ric)||U[i][R]<=0)return 4;
            if(d.co>maxco){maxco=d.co;peak=(i-L)*dx;}
            minA=min(minA,d.hp);maxB=max(maxB,d.hm);
            miny=min(miny,d.yp);maxy=max(maxy,d.yp);
            maxric=max(maxric,abs(d.ric));
            ce=max({ce,abs(d.cin),abs(d.cout)});de=max(de,d.cons);
            ci+=dx*(abs(d.cin)+abs(d.cout));
            cv+=dx*d.cons;
            if(stride>0&&(i-L)%stride==0&&(wide?j%10==0:j%2==0))
                cout<<t<<','<<(i-L)*dx<<','<<d.co<<','<<d.yp<<','<<d.hp<<','<<d.hm<<','<<d.ric<<','<<U[i][R]<<','<<U[i][S]<<'\n';
        }
        Diag d(&U[test],dx);
        cerr<<t<<','<<peak<<','<<maxco<<','<<minA<<','<<maxB<<','<<miny<<','<<maxy<<','<<ce<<','<<de<<','<<ci<<','<<cv<<','<<maxric
            <<','<<d.co<<','<<d.hp<<','<<d.hm<<','<<d.ric<<','<<U[test][R]<<','<<U[test][S]<<','<<d.yp<<','<<dt<<'\n';
        if(j<updates)for(int s=0;s<rounds;s++)rk(U,W,T,K,dx,dt,0,NN-1);
    }
}
