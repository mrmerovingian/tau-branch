// Matched ingoing Vaidya pulse in a bouncing effective medium.
// Unknowns on v=const. d=1-Gamma and c=C-C0 are kept as small quantities.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace std;
using State=array<double,9>;
enum {t,A,P,L,Z,d,J,c,G};
constexpr double k=1.8078, lambda0=.05317, C0=k+lambda0, T=.001;
double base(double t){
    double s=sinh(1.5*sqrt(lambda0)*t);
    return cbrt(1+(k+2*lambda0)*s*s/lambda0);
}
double beta(double t){
    double a=base(t);
    return (k+2*lambda0)*sinh(3*sqrt(lambda0)*t)/(2*sqrt(lambda0)*a*a);
}
double etaStep(double t,double h){
    double k1=base(t),k2=base(t+h*k1/2),k3=base(t+h*k2/2),k4=base(t+h*k3);
    return t+h*(k1+2*k2+2*k3+k4)/6;
}
double step5(double x){return x<=0?0:x>=1?1:x*x*x*(10+x*(-15+6*x));}
double dh(double x){return x<=0||x>=1?0:30*x*x*(1-x)*(1-x);}
double ddh(double x){return x<=0||x>=1?0:60*x*(1-x)*(1-2*x);}

double h0=0;
// Closed homogeneous background. Independent variable is conformal time.
struct Closed {
    double x=1,u=0,tau=0;
    Closed(){
        for(int i=0;i<6;i++)
            x-=(lambda0*x*x+k*x-C0-h0*pow(x,4./3))/(2*lambda0*x+k-4*h0*cbrt(x)/3);
    }
    void advance(double step){
        auto slope=[](double x,double u){
            double r=cbrt(x);
            return array<double,3>{u*r,r*(9*lambda0*x+4.5*k-6*h0*r),r};
        };
        auto inc=[&](auto v,double h){return slope(x+h*v[0],u+h*v[1]);};
        auto first=slope(x,u),second=inc(first,step/2),third=inc(second,step/2),last=inc(third,step);
        auto delta=[&](int i){return step*(first[i]+2*second[i]+2*third[i]+last[i])/6;};
        x+=delta(0);u+=delta(1);tau+=delta(2);
    }
};
double distance(double x){return h0?asin(sqrt(h0)*x)/sqrt(h0):x;}

struct Slab {
    int bit,n,nt,size;
    double mass,noise;
    vector<State> state;
    vector<double> a,ai,bi,chi,w,li,logAlpha;
    Slab(int b,int level,double m,double f=0):bit(b),n(level),nt(12*n),mass(m),noise(f){
        for(int i=0;i<248*n;i++)a.push_back(.019+i*.000125/n);
        for(int i=0;i<=760*n;i++)a.push_back(.05+i*.00125/n);
        size=int(a.size());
        Closed ref;
        double time=0,previous=.05;
        for(int i=0;i<248*n;i++)time=etaStep(time,.000125/n);
        for(int i=0;i<size;i++){
            if(i)time=etaStep(time,a[i-1]-a[i]);
            double r=base(time),u=beta(time);
            const double x=a[i],gamma=sqrt(1-h0*x*x);
            if(h0){
                int sub=i?4:248*n;
                double step=(distance(previous)-distance(x))/sub;
                for(int j=0;j<sub;j++)ref.advance(step);
                time=ref.tau;r=cbrt(ref.x);u=ref.u/(3*r*r);previous=x;
            }
            li.push_back(r/gamma);logAlpha.push_back(u/gamma-h0*x/(gamma*gamma));
            state.push_back({time,r,u,r/gamma,u/gamma,h0*x*x/(1+gamma),-h0*x/gamma,0,0});
            ai.push_back(r);bi.push_back(u);
        }
        chi.resize(size);w.resize(size);
    }
    vector<State> rhs(const vector<State>& z,double phase){
        vector<State> res(size);
        const double dm=mass*dh(phase);
        double depth[2]={1.1,1.2};
        for(int i=size-1;i>=0;--i){
            auto &s=z[i];
            const double x=a[i],r=x*s[A],u=x*s[P],gam=1-s[d],b=gam-u,C=C0+s[c];
            const double e=s[d]*(2-s[d])/(x*x),q=s[P]*s[P]+e;
            const double inv6=1/pow(s[A],6),p=-3*(lambda0+C*inv6);
            const double B=r*(q/(s[A]*s[A])+p)/2;
            double g=0,ga=0;
            if(i==size-1)w[i]=b;
            else w[i]=w[i+1]*exp((a[i+1]-x)*(s[Z]+z[i+1][Z])/2);
            assert(w[i]>.84 && w[i]<2.4);
            chi[i]=0;
            for(int kind=0;kind<2;kind++){
                const double frac=(kind==bit?1-noise:noise);
                const double lower=kind?.04:.02,width=kind?.005:.01;
                if(x>lower+width+.001+1e-12)chi[i]+=frac;
                else if(x>=lower-.001-1e-12){
                    double &y=depth[kind];
                    double alpha=1/(width*li[i]);
                    if(x<lower+width+.001-1e-12)
                        y-=(a[i+1]-x)*(s[L]/li[i]+z[i+1][L]/li[i+1])/(2*width);
                    chi[i]+=frac*step5(y);
                    double part=frac*dh(y)*alpha;
                    g+=part;
                    ga+=logAlpha[i]*part+frac*ddh(y)*alpha*alpha*s[L];
                    if(abs(x-lower+.001)<1e-10)assert(y<0);
                }
            }
            const double pt=p+9*C*inv6-1.5*inv6*r*(s[G]+6*C/x)/(gam*s[L]);
            const double dt=T*w[i],kick=dm/(w[i]*r),f=2*dm/(3*inv6*w[i]*r*r);
            res[i]={dt,dt*s[P],(-kick*chi[i]-dt*B)/x,dt*s[Z],
                    dt*((s[L]*B-s[Z]*u+s[J])/r-s[L]*pt),
                    kick*chi[i],-kick*(s[L]*g+chi[i]*(s[Z]-s[L]*b/r)),
                    f*g,f*(ga+g*(4*s[L]*b/r-6/x+s[Z]))};
        }
        return res;
    }
    vector<State> add(const vector<State>& r,double h){
        auto z=state;
        for(int i=0;i<size;i++)for(int p=0;p<9;p++)z[i][p]+=h*r[i][p];
        return z;
    }
    void run(){
        double h=1./nt;
        for(int j=0;j<nt;j++){
            auto k1=rhs(state,j*h);
            auto k2=rhs(add(k1,h/2),(j+.5)*h);
            auto k3=rhs(add(k2,h/2),(j+.5)*h);
            auto k4=rhs(add(k3,h),(j+1)*h);
            for(int i=0;i<size;i++)for(int p=0;p<9;p++)
                state[i][p]+=h*(k1[i][p]+2*k2[i][p]+2*k3[i][p]+k4[i][p])/6;
        }
        rhs(state,1);
        for(int i=0;i<size;i++){
            auto &s=state[i];
            double x=a[i],r=x*s[A],q=s[P]*s[P]+s[d]*(2-s[d])/(x*x);
            double rho=q/(s[A]*s[A])+2*(x*s[P]*s[Z]-s[J])/(s[L]*r);
            double K=s[A]*(q-lambda0*s[A]*s[A])+(C0+s[c])/pow(s[A],3);
            cout<<bit<<','<<n<<','<<mass<<','<<noise<<','<<x<<','<<ai[i]<<','<<bi[i]<<','<<chi[i];
            for(auto v:s)cout<<','<<v;
            cout<<','<<w[i]<<','<<K<<','<<rho<<'\n';
        }
    }
};
int main(int argc,char**){
    if(argc>1)h0=2e-5;
    cout<<setprecision(17)<<"bit,n,mass,noise,a,Ai,bi,transmitted,t,A,P,L,Z,deficit,J,delta_C,G,w,K,rho\n";
    for(int n:{1,2,4})for(int b:{0,1})Slab(b,n,1e-12).run();
    for(int b:{0,1})for(double f:{.2,.5})Slab(b,4,1e-12,f).run();
    for(double m:{0.,5e-13})Slab(0,2,m).run();
}
