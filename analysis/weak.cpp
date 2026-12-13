// Local characteristic continuation in the regular coordinate V.
// The incoming tail is REPLACED on U=-32. This is not a continuation
// of the unmodified power-law experiment. See notes/weak.md.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr double pi=3.14159265358979323846,D=4*pi/3,k=2.13;
double phi(double z){return tanh(sqrt(D)*z)/sqrt(D);}
double B(double z){double x=phi(z);return 1-D*x*x;}
struct X{double a,l,z;};  // R², log(F_reg), chi
X add(X x,double q,X y){return {x.a+q*y.a,x.l+q*y.l,x.z+q*y.z};}
X mean(X x,X y){return {.5*(x.a+y.a),.5*(x.l+y.l),.5*(x.z+y.z)};}
double E(X x){return exp(x.l)/B(x.z);}
double radius(X x){return sqrt(x.a/B(x.z));}
// u, v are edge increments, not quotients by the small cell widths.
X mixed(X x,X u,X v,double area){
    double a=1/x.a,g=area*exp(x.l),q=k*B(x.z)*a*a;
    return {-.5*g*(1-3*q),
            .5*a*(u.a*v.a*a+g*(1-9*q))-8*pi*u.z*v.z,
            -.5*a*(u.a*v.z+v.a*u.z)+.25*g*q*phi(x.z)*a};
}
struct Ray{double R,p;};   // p=R_V on the affinely normalised boundary
Ray move(Ray x,double q,Ray y){return {x.R+q*y.R,x.p+q*y.p};}
template<class Rate> Ray step(Ray x,double t,double h,Rate f){
    Ray a=f(t,x),b=f(t+h/2,move(x,h/2,a)),c=f(t+h/2,move(x,h/2,b)),d=f(t+h,move(x,h,c));
    return move(x,h/6,{a.R+2*(b.R+c.R)+d.R,a.p+2*(b.p+c.p)+d.p});
}
struct Clock{double U,P,T;};
Clock shift(Clock x,double d,Clock y){return {x.U+d*y.U,x.P+d*y.P,x.T+d*y.T};}
struct Field{X x,u;};
struct Grid{
    int n,m;
    double h;
    vector<X> x;
    Grid(int n,int m,double h):n(n),m(m),h(h),x((n+1)*(m+1)){}
    X& at(int i,int j){return x.at(i*(m+1)+j);}
    // Four adjacent rows for the metric and its U derivative.
    Field sample(double U,int j){
        double s=(U+32)/h;
        int i=int(floor(s));double t=s-i;
        if(i<1 || i+2>n)throw runtime_error("clock left the strip");
        X a=at(i-1,j),b=at(i,j),c=at(i+1,j),d=at(i+2,j);
        X p=add(c,-1,a),q=add(add(add(a,2,c),-2.5,b),-.5,d);
        X r=add(add(add({},-.5,a),1.5,b),-1.5,c);r=add(r,.5,d);
        return {add(add(add(b,.5*t,p),t*t,q),t*t*t,r),
                add(add(add({},.5/h,p),2*t/h,q),3*t*t/h,r)};
    }
    Clock speed(Clock c,int j,bool mid=false){
        Field a=sample(c.U,j);
        if(mid){
            Field b=sample(c.U,j+1);
            a={mean(a.x,b.x),mean(a.u,b.u)};
        }
        double g=E(a.x);
        return {g/c.P,2*g*(a.u.l+2*D*phi(a.x.z)*a.u.z),g/sqrt(c.P)};
    }
};
int main(int argc,char**argv)try{
    // Resolution factor 1,2,4. The initial U-cut is sampled at 0.05.
    if(argc!=8)return 2;
    int res=stoi(argv[1]),mode=stoi(argv[3]);
    double beta=stod(argv[2]),sign=stod(argv[4]),gamma=stod(argv[5]),P0=stod(argv[6]);
    if((res!=1 && res!=2 && res!=4) || beta<.625 || beta>1 || mode<0 || mode>1 || P0<=0)
        throw runtime_error("invalid parameter");
    int n=90*res,jc=64*res,m=jc+240*res;
    double h=.2/res,du=.24/(m-jc);
    Grid grid(n,m,h);
    vector<double> V(m+1);
    vector<X> dv(m);
    double F0=0,chi_v=0;
    Ray in{};
    for(int i=0;i<=360;i++){
        double U,v,ph,zu,zv,F,r,dr,dl,ru,rv,Z,me,mj,lw,pu,pv;
        if(!(cin>>U>>v>>ph>>zu>>zv>>F>>r>>dr>>dl>>ru>>rv>>Z>>me>>mj>>lw>>pu>>pv)
           || abs(U+32-.05*i)>1e-8)throw runtime_error("incomplete transverse data");
        double z=sign*atanh(sqrt(D)*ph)/sqrt(D);
        double R=r*sqrt(B(z));
        if(!i){F0=F;chi_v=sign*zv;in={R,rv/F};}
        if(i%(4/res)==0)grid.at(i/(4/res),0)={R*R,log(F/F0),z};
    }
    const double delta=F0/gamma,z0=grid.at(0,0).z;
    const double core=stod(argv[7]),ell=pow(core,8); // fraction of the affine interval
    if(core<0 || core>=1 || core*jc!=round(core*jc))throw runtime_error("core grid");
    // In the optional core the incoming derivative decreases linearly to zero.
    auto integral=[&](double s){
        double t=pow(s,8);
        if(s>=core)return (1-pow(s,8*beta))/beta;
        return (1-pow(ell,beta))/beta+.5*pow(ell,beta)*(1-pow(t/ell,2));
    };
    const double energy=chi_v*chi_v/(gamma*F0*(2*beta-1));
    // V=-delta(1-t)^8 regularises the integrable singularity in chi_V² dV.
    auto prev=[&](double t,Ray x){
        double s=1-t;
        double power=s>=core?pow(s,8*(2*beta-1)-1):pow(ell,2*beta-4)*pow(s,23);
        return Ray{x.p*8*delta*pow(s,7),-4*pi*x.R*8*(2*beta-1)*energy*power};
    };
    const double R0=in.R,Z0=-2*in.p;
    V[0]=-delta;
    for(int j=1;j<=jc;j++){
        double s=double(jc-j)/jc;
        V[j]=-delta*pow(s,8);
        in=step(in,double(j-1)/jc,1./jc,prev);
        grid.at(0,j)={in.R*in.R,0,z0+chi_v/gamma*integral(s)};
    }
    double zc=grid.at(0,jc).z,Rc=in.R,Zc=-2*in.p;
    // Neither boundary rule receives an external bit. Hold chi or r phi
    // equal to the corresponding inherited trace, and solve R_VV again.
    double psi=Rc*sinh(sqrt(D)*zc)/sqrt(D);
    auto postZ=[&](double R){return mode?asinh(sqrt(D)*psi/R)/sqrt(D):zc;};
    auto next=[&](double,Ray x){
        double dz=mode?-phi(postZ(x.R))*x.p/x.R:0;
        return Ray{x.p,-4*pi*x.R*dz*dz};
    };
    for(int j=jc+1;j<=m;j++){
        V[j]=(j-jc)*du;
        in=step(in,V[j-1],du,next);
        if(!(in.R>0))throw runtime_error("boundary caustic");
        grid.at(0,j)={in.R*in.R,0,postZ(in.R)};
    }
    for(int j=0;j<m;j++)dv[j]=add(grid.at(0,j+1),-1,grid.at(0,j));
    double minR=in.R,cU=0,cV=0,jump=0;
    // Track (R R_V)_U independently on the interface.
    double J=-Rc*Zc/2;
    auto current=[](X x){return -.25*exp(x.l)*(1-3*k*B(x.z)/(x.a*x.a));};
    for(int i=0;i<n;i++){
        X u=add(grid.at(i+1,0),-1,grid.at(i,0));
        for(int j=0;j<m;j++){
            X sw=grid.at(i,j),v=dv[j],s{};
            for(int it=0;it<4;it++){
                X mid=add(add(sw,1,mean(u,v)),.25,s);
                s=mixed(mid,add(u,.5,s),add(v,.5,s),h*(V[j+1]-V[j]));
            }
            u=add(u,1,s);dv[j]=add(v,1,s);
            X x=grid.at(i+1,j+1)=add(grid.at(i,j+1),1,u);
            if(!(x.a>0 && B(x.z)>0 && isfinite(E(x)) && E(x)>0))throw runtime_error("singular grid");
            minR=min(minR,sqrt(x.a));
        }
        J+=h*.5*(current(grid.at(i,jc))+current(grid.at(i+1,jc)));
        double fromRight=(-3*grid.at(i+1,jc).a+4*grid.at(i+1,jc+1).a-grid.at(i+1,jc+2).a)/(4*du);
        jump=max(jump,abs(J-fromRight));
    }
    // Absolute null-constraint residuals, only on the uniform V>0 patch.
    auto residual=[](X a,X b,X c,double ds){
        double x=sqrt(a.a),y=sqrt(b.a),z=sqrt(c.a);
        return abs((z-2*y+x-.25*(c.l-a.l)*(z-x)+pi*y*(c.z-a.z)*(c.z-a.z))/(ds*ds));
    };
    for(int i=1;i<n;i++)for(int j=jc+1;j<m;j++){
        cU=max(cU,residual(grid.at(i-1,j),grid.at(i,j),grid.at(i+1,j),h));
        cV=max(cV,residual(grid.at(i,j-1),grid.at(i,j),grid.at(i,j+1),du));
    }
    Clock c{-16,P0,0};double crossing=0;
    cout<<setprecision(17);
    for(int j=0;j<=m;j++){
        if(j==jc)crossing=c.T;
        X x=grid.sample(c.U,j).x;
        if(!(c.P>0 && isfinite(c.T)))throw runtime_error("clock");
        if(j>=jc)cout<<V[j]<<' '<<c.T-crossing<<' '<<c.U<<' '<<c.P<<' '
                      <<radius(x)<<' '<<phi(x.z)<<' '<<E(x)<<'\n';
        if(j==m)break;
        double dV=V[j+1]-V[j];
        Clock mid=shift(c,dV/2,grid.speed(c,j));
        c=shift(c,dV,grid.speed(mid,j,true));
    }
    cerr<<setprecision(17)<<F0<<' '<<chi_v<<' '<<R0<<' '<<Z0<<' '
        <<energy*(1-(1-(2*beta-1)/3)*pow(ell,2*beta-1))<<' '
        <<Rc<<' '<<Zc<<' '<<minR<<' '<<cU<<' '<<cV<<' '<<jump<<' '<<crossing<<'\n';
}catch(const exception&err){cerr<<err.what()<<'\n';return 1;}
