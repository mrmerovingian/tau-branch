// Two self-gravitating scalar fields. Coordinates and time in units of R0.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
#include <string>
using namespace std;
enum {W,WT,S,ST,Y,YT,Z,ZT};
using State=array<double,8>;
using Mesh=vector<State>;
double bump(double y){
    double t=(y+.18)/.02;
    return abs(t)<1?exp(1-1/(1-t*t)):0.;
}
struct Ring {
    int k,n,receiver;
    double dx,d,alpha,q2;
    bool charged;
    double maxerr=0,signmargin=100.,integral=0.,largest=-1.e30;
    Mesh z,tmp,k1,k2,k3,k4;
    Ring(int cells,double r,double signal,bool experiment,double q):
        k(cells),n((experiment?24:12)*k),receiver(n/2+2*k/5),dx(.1/k),d(r*r),alpha(signal),
        q2(q*q),charged(experiment),
        z(n),tmp(z),k1(z),k2(z),k3(z),k4(z){
        for(int i=0;i<n;++i){
            double theta=alpha*bump((i-n/2)*dx);
            double p=charged?sqrt(1.9608-6*d-2*q2):sqrt(2*(1+3*.02*.02-3*d));
            z[i]={1,.04,0,charged?-.5:.02,0,p*cos(theta),0,p*sin(theta)};
        }
    }
    double first(const Mesh& a,int i,int j) const{
        return (a[(i+n-2)%n][j]-8*a[(i+n-1)%n][j]+8*a[(i+1)%n][j]-a[(i+2)%n][j])/(12*dx);
    }
    double second(const Mesh& a,int i,int j) const{
        double u=a[i][j];
        return (16*((a[(i+n-1)%n][j]-u)+(a[(i+1)%n][j]-u))
               -(a[(i+n-2)%n][j]-u)-(a[(i+2)%n][j]-u))/(12*dx*dx);
    }
    double rhs(const Mesh& a,Mesh& out){
        for(int i=0;i<n;i++){
            auto [w,wt,s,st,y,yt,b,bt]=a[i];
            double A=exp(2*s),wx=first(a,i,W);
            double C=(A+(wt*wt-wx*wx)/(4*w))/w;
            double V=d*(3+(y*y+b*b)/w);
            double EM=q2/(w*w);
            double Q=A*(V+EM-2*d)-C;
            double v0=yt-wt*y/(2*w),v1=bt-wt*b/(2*w);
            double x0=first(a,i,Y)-wx*y/(2*w),x1=first(a,i,Z)-wx*b/(2*w);
            out[i]={wt,second(a,i,W)+2*A*(V*w+q2/w-1),
                    st,second(a,i,S)+C-2*A*EM+.5*(x0*x0+x1*x1-v0*v0-v1*v1)/w,
                    yt,second(a,i,Y)+Q*y,bt,second(a,i,Z)+Q*b};
        }
        return exp(a[receiver][S]);
    }
    void add(const Mesh& v,double h){
        for(int i=0;i<n;i++)for(int j=0;j<8;j++)tmp[i][j]=z[i][j]+h*v[i][j];
    }
    void advance(double h){
        double t1=rhs(z,k1);add(k1,h/2);
        double t2=rhs(tmp,k2);add(k2,h/2);
        double t3=rhs(tmp,k3);add(k3,h);
        double t4=rhs(tmp,k4);
        integral+=h*(t1+2*t2+2*t3+t4)/6;
        for(int i=0;i<n;i++)for(int j=0;j<8;j++)
            z[i][j]+=h*(k1[i][j]+2*k2[i][j]+2*k3[i][j]+k4[i][j])/6;
    }
    void inspect(double t){
        for(int i=0;i<n;i++){
            auto [w,wt,s,st,y,yt,b,bt]=z[i];
            double wx=first(z,i,W),sx=first(z,i,S),a=exp(2*s);
            double wtt=second(z,i,W)+2*a*(d*(3*w+y*y+b*b)+q2/w-1);
            double x=(i-n/2)*dx;
            // Both null constraints, multiplied by 2 sqrt(w).
            for(int j : {-1,1}){
                double dw=wt+j*wx;
                double dy=yt+j*first(z,i,Y)-dw*y/(2*w);
                double db=bt+j*first(z,i,Z)-dw*b/(2*w);
                double err=wtt+second(z,i,W)+2*j*first(z,i,WT)-dw*dw/(2*w)
                          -2*(st+j*sx)*dw+dy*dy+db*db;
                maxerr=max(maxerr,abs(err));
                if(t>=.05-1.e-10)largest=max(largest,dw);
            }
            if(x>=.035-1.e-10&&x<=.045+1.e-10&&t>=.25-1.e-10&&t<=.28+1.e-10&&alpha!=0)
                signmargin=min(signmargin,b/(alpha*sqrt(w)));
        }
    }
    void simulate(bool frames){
        double dt=dx*.4;
        int skip=k/20,steps=charged?45*k/2:7*k;
        for(int i=0;i<=steps;i++){
            if(i%skip==0){
                double t=i*dt;
                inspect(t);
                auto at=z[receiver];
                if(frames){
                    cout<<"t "<<t<<" "<<integral<<" "<<at[Z]/sqrt(at[W])<<" "
                        <<at[Y]/sqrt(at[W])<<" "<<sqrt(at[W])<<" "<<at[WT]/at[W]<<"\n";
                    if(!charged && i%(skip*5)==0){
                        for(int j=3*k;j<=7*k;j+=k/20){
                            auto p=z[j];
                            cout<<"x "<<t<<" "<<(j-6*k)*dx<<" "<<p[Z]/sqrt(p[W])
                                <<" "<<sqrt(p[W])<<" "<<(p[WT]+abs(first(z,j,W)))/p[W]<<"\n";
                        }
                    }
                }
            }
            if(i<steps)advance(dt);
        }
        cout<<"r "<<z[receiver][Z]/sqrt(z[receiver][W])<<" "<<integral<<" "<<signmargin
            <<" "<<maxerr<<" "<<largest<<" "<<sqrt(z[receiver][W])<<" "<<z[receiver][Y]<<"\n";
    }
};
int main(int argc,char **argv){
    bool experiment=argc==2&&string(argv[1])=="--charged";
    if(argc>1&&!experiment)return 1;
    ios::sync_with_stdio(false);cout<<setprecision(16);
    int k,frames;
    double r,alpha,q=0;
    while(cin>>k>>r>>alpha>>frames){
        if(k<=0||k%20||r<=0||r>.002||abs(alpha)>1)return 1;
        if(experiment && (!(cin>>q)||q<0||q>.01||abs(alpha)>.35))return 1;
        Ring ring(k,r,alpha,experiment,q);
        ring.simulate(frames);
    }
}
