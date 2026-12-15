// Independent characteristic calculation of a single observer coordinate.
// Evolve both Raychaudhuri constraints instead of the angular Einstein equation.
// Each RK stage uses exact shifts. No interpolation or boundary values.
#include <cmath>
#include <cstdlib>
#include <array>
#include <iostream>
#include <vector>
#include <iomanip>
using namespace std;
enum {r,s,y,ap,am,sp,sm,pp,pm,cp,cm,nvar};
using Fields=array<double,nvar>;
using Line=vector<Fields>;
constexpr int speed[nvar]={0,0,0,1,-1,-1,1,-1,1,-1,1};
const double ri=.8960743694642785,H=-.19585723871311234;
const double Rb=sin(1.20)/ri,vi=sqrt(.02)*ri*ri*ri,E=3*(ri*ri+H*H)-vi*vi/2;
double w;
struct Gate {
    double v,d;
    Gate(double x){
        if(x<=0){v=d=0;return;}
        if(x>=1){v=1;d=0;return;}
        double u=(2*x-1)/(2*x*(1-x));
        v=.5+.5*tanh(u);
        d=(1/(x*x)+1/((1-x)*(1-x)))/pow(2*cosh(u),2);
    }
};
double V(double u){return E*(Gate(1.5-2*u/w).v+Gate(2*u/w-2.5).v);}
struct Init{
    double rs,ps,ht,hr,Y,Pt,Px;
    Init(double R,double p){
        Gate t((R/Rb-1)/.009),a((R/Rb-1.01)/.01);
        ht=H*(1-t.v);hr=ht-H*R*t.d/(Rb*.009);
        Y=w*a.v;Pt=vi*(1-t.v);Px=w*a.d*p/(Rb*.01);
        rs=p;ps=(1-p*p)/(2*R)+.5*R*(ht*ht+2*ht*hr-.5*(Pt*Pt+Px*Px)-V(Y));
    }
};
double pulse(double z){return Gate(4*z).v*Gate(4*(1-z)).v;}
Line init(int centre,int steps,double dx,double amp){
    Line u(2*steps+1);
    double R=Rb,p=cos(1.2);
    for(int j=min(0,centre-steps);j<=centre+steps;j++){
        const double xi=1.2+j*dx*ri;
        if(j<=0){R=sin(xi)/ri;p=cos(xi);}
        Init a(R,p);
        if(j>=centre-steps){
            double g=j>=0?0:-amp*(pulse(512*(1.13-xi))-pulse(512*(xi-1.13)-1))*pow(sin(1.13)/sin(xi),2);
            double v=sqrt(a.Pt*a.Pt-g*g);
            u[j-centre+steps]={R,0.,a.Y,p-R*a.ht,-p-R*a.ht,-a.hr,-a.hr,v+a.Px,v-a.Px,g,g};
        }
        if(j<0)continue;
        Init b(R+.5*dx*a.rs,p+.5*dx*a.ps),c(R+.5*dx*b.rs,p+.5*dx*b.ps),d(R+dx*c.rs,p+dx*c.ps);
        R+=dx*(a.rs+2*b.rs+2*c.rs+d.rs)/6;
        p+=dx*(a.ps+2*b.ps+2*c.ps+d.ps)/6;
    }
    return u;
}
Fields f(const Fields& u){
    const double R=u[r],h=exp(2*u[s]),a=h*u[ap],b=h*u[am],p=u[pp],q=u[pm],c=u[cp],d=u[cm];
    const double sigma=(h+a*b)/(R*R)-(p*q+c*d)/2;
    const double pot=2*E/w*(Gate(2*u[y]/w-2.5).d-Gate(1.5-2*u[y]/w).d);
    const double field=-(a*q+b*p)/R-h*pot,chi=-(a*d+b*c)/R;
    return { .5*(a+b),.5*(u[sp]+u[sm]),.5*(p+q),-R*(p*p+c*c)/(2*h),-R*(q*q+d*d)/(2*h),
             sigma,sigma,field,field,chi,chi };
}
int main(int argc,char** argv){
    if(argc!=4)return 2;
    int n=atoi(argv[1]),wide=atoi(argv[2]);
    // Both the probe position and every sampling time must land on the grid.
    const int density_step=wide?1000:200000;
    const double amplitude=atof(argv[3]);
    if((wide!=0&&wide!=1)||n<density_step||n%density_step||
       !isfinite(amplitude)||abs(amplitude)>.05)return 2;
    double T=wide?.38:.0001,dx=1./n;
    w=wide?.09:.0001;
    int m=lround(T*n),center=lround(n*(wide?-.27:.054));
    if(m%2||abs(m*dx-T)>1.e-10)return 3;
    Line a=init(center,m,dx,amplitude);
    Line b(a),k1(a),k2(a),k3(a),c(a);
    cout<<setprecision(15);
    for(int j=0;j<=m;j+=2){
        const auto& u=a[m];
        double g=exp(u[s]),dp=g*u[ap],dm=g*u[am];
        double ric=4*V(u[y])-(u[pp]*u[pm]+u[cp]*u[cm])/(g*g);
        if(!isfinite(ric)||!isfinite(dp+dm))return 4;
        if(j%(wide?n/500:n/100000)==0)
            cout<<j*dx<<','<<1+dp*dm<<','<<dp<<','<<dm<<','<<ric<<','<<u[r]<<','<<u[s]<<','<<u[y]/w<<'\n';
        if(j==m)break;
        // A characteristic entering cell i at time t+2 dx left i-2*speed.
        for(int i=j;i<=2*m-j;i++)k1[i]=f(a[i]);
        for(int i=j+1;i<2*m-j;i++){
            for(int l=0;l<nvar;l++){
                int h=i-speed[l];
                b[i][l]=a[h][l]+dx*k1[h][l];
            }
            k2[i]=f(b[i]);
            for(int l=0;l<nvar;l++)b[i][l]=a[i-speed[l]][l]+dx*k2[i][l];
            k3[i]=f(b[i]);
        }
        for(int i=j+2;i<=2*m-j-2;i++){
            for(int l=0;l<nvar;l++)c[i][l]=a[i-2*speed[l]][l]+2*dx*k3[i-speed[l]][l];
            Fields k4=f(c[i]);
            for(int l=0;l<nvar;l++){
                int h=i-speed[l],g=i-2*speed[l];
                b[i][l]=a[g][l]+dx/3*(k1[g][l]+2*(k2[h][l]+k3[h][l])+k4[l]);
            }
        }
        b.swap(a);
    }
}
