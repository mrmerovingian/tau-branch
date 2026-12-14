// Einstein--Klein--Gordon on a compact spherical slice, 8 pi G = 1.
// ds^2 = exp(2s)(-dt^2 + dx^2) + r^2 dOmega^2. y=r*phi.
// Fourth-order method of lines. The subtracted mass is integrated from each pole.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr double pi=3.14159265358979323846;
enum {R,V,S,H,Y,U};
using State=array<double,6>;
using Mesh=vector<State>;
double bump(double x,double c,double w){
    double z=(x-c)/w;
    return abs(z)<1?exp(1.-1./(1.-z*z)):0;
}
struct Evolution {
    int n;
    double start,source;
    double dx,clock=0,peak=0,momentum=0,defect=0,pole=0,mismatch=0;
    Mesh z,temp,k1,k2,k3,k4;
    vector<double> phi,pt,px,rx,e2,mass,flux,w;
    Evolution(int N,double initial,double center):n(N),start(initial),source(center),dx(pi/n),z(n+1),temp(z),k1(z),k2(z),k3(z),k4(z),
        phi(n+1),pt(phi),px(phi),rx(phi),e2(phi),mass(phi),flux(phi),w(phi){}
    void setup(const vector<double>& psi,double amplitude,int word,double background,int count){
        for(int i=0;i<=n;i++){
            double x=i*dx,a=psi[i]*psi[i]/cos(start),r=(i==0||i==n)?0:a*sin(x);
            double velocity=background*(bump(x,.91,.07)+bump(pi-x,.91,.07));
            for(int j=0;j<count;j++){
                double center=source+(j-(count-1)*.5)*.05,width=count==1?.08:.021;
                int sign=(word>>(count-1-j))&1?-1:1;
                velocity+=sign*bump(x,center,width)+bump(pi-x,center,width);
            }
            velocity*=amplitude;
            z[i]={r,r*a*sin(start),log(a),a*sin(start),0,r*a*velocity};
        }
    }
    // Smooth reflection across each pole. r and y are odd, s and phi even.
    double val(const Mesh& q,int i,int j) const {
        if(i>=0&&i<=n)return q[i][j];
        return ((j==S||j==H)?1:-1)*q[i<0?-i:2*n-i][j];
    }
    double first(const Mesh& q,int i,int j) const {
        return (val(q,i-2,j)-8*val(q,i-1,j)+8*val(q,i+1,j)-val(q,i+2,j))/(12*dx);
    }
    double second(const Mesh& q,int i,int j) const {
        return (-(val(q,i-2,j)+val(q,i+2,j)-2*q[i][j])
                +16*(val(q,i-1,j)+val(q,i+1,j)-2*q[i][j]))/(12*dx*dx);
    }
    double value(int i) const {return phi[i<0?-i:i>n?2*n-i:i];}
    double integrate(int direction){
        int a=direction>0?0:n;
        mass[a]=0;
        double h=dx*direction/24.;
        for(int k=1;k<=n/2;k++){
            int b=a+direction;
            if(k==1) mass[b]=h*(9*flux[a]+19*flux[b]-5*flux[b+direction]+flux[b+2*direction]);
            else mass[b]=mass[a]+h*(13*(flux[a]+flux[b])-flux[a-direction]-flux[b+direction]);
            a=b;
        }
        return mass[a];
    }
    double rhs(const Mesh& q,Mesh& out,bool diagnostic=false){
        for(int i=0;i<=n;i++){
            auto [r,v,s,h,y,u]=q[i];
            e2[i]=exp(2*s);
            rx[i]=first(q,i,R);
            if(i==0||i==n){
                phi[i]=first(q,i,Y)/rx[i];
                pt[i]=(first(q,i,U)-first(q,i,V)*phi[i])/rx[i];
            }else{
                phi[i]=y/r;
                pt[i]=(u-v*phi[i])/r;
            }
        }
        for(int i=0;i<=n;i++){
            px[i]=(value(i-2)-8*value(i-1)+8*value(i+1)-value(i+2))/(12*dx);
            double density=(pt[i]*pt[i]+px[i]*px[i])*.5/e2[i]+phi[i]*phi[i];
            flux[i]=.5*q[i][R]*q[i][R]*(density*rx[i]-pt[i]*px[i]*q[i][V]/e2[i]);
        }
        double mN=integrate(1),mS=integrate(-1);
        mass[n/2]=.5*(mN+mS);
        if(diagnostic)mismatch=max(mismatch,abs(mN-mS));
        for(int i=0;i<=n;i++){
            auto [r,v,s,h,y,u]=q[i];
            double p2=phi[i]*phi[i];
            bool center=i==0||i==n;
            w[i]=center?(.5*pt[i]*pt[i]+e2[i]*p2)/3:2*e2[i]*mass[i]/(r*r*r);
            double interaction=e2[i]*p2-w[i];
            out[i]={v,second(q,i,R)+(2*e2[i]+interaction)*r,
                    h,second(q,i,S)+e2[i]+w[i]+.5*(px[i]*px[i]-pt[i]*pt[i]),
                    u,second(q,i,Y)+interaction*y};
            if(center) out[i][R]=out[i][V]=out[i][Y]=out[i][U]=0;
            if(diagnostic){
                if(!isfinite(w[i])||(!center&&r<=0))throw runtime_error("invalid spherical geometry");
                if(center)pole=max(pole,abs(abs(rx[i])-exp(s)));
                double angular=1+(v*v-rx[i]*rx[i])/e2[i]-r*r-(center?0:2*mass[i]/r);
                double mixed=first(q,i,V)-v*first(q,i,S)-h*rx[i]+.5*r*pt[i]*px[i];
                defect=max(defect,abs(angular));
                momentum=max(momentum,abs(mixed));
                peak=max(peak,abs(w[i]));
            }
        }
        return exp(q[0][S]);
    }
    void add(const Mesh& k,double step){
        for(int i=0;i<=n;i++)for(int j=0;j<6;j++)temp[i][j]=z[i][j]+step*k[i][j];
    }
    void step(double dt){
        double t1=rhs(z,k1);
        add(k1,dt/2);
        double t2=rhs(temp,k2);
        add(k2,dt/2);
        double t3=rhs(temp,k3);
        add(k3,dt);
        double t4=rhs(temp,k4);
        for(int i=0;i<=n;i++)for(int j=0;j<6;j++)
            z[i][j]+=dt*(k1[i][j]+2*k2[i][j]+2*k3[i][j]+k4[i][j])/6;
        clock+=dt*(t1+2*t2+2*t3+t4)/6;
    }
    void output(int j,double time,bool profile){
        rhs(z,k1,true);
        double vol=0;
        for(int i=1;i<n;i++)vol+=exp(z[i][S])*z[i][R]*z[i][R];
        cout<<"t "<<j<<" "<<time<<" "<<clock<<" "<<phi[0]<<" "<<pt[0]/exp(z[0][S])
            <<" "<<exp(z[0][S])<<" "<<cbrt(vol*dx*2/pi)<<" "<<w[0]
            <<" "<<z[n/2][R]<<" "<<mass[n/2]<<" "<<peak<<" "<<defect<<" "<<momentum<<" "<<pole<<" "<<mismatch<<"\n";
        if(profile){
            for(int i=0;i<=n;i+=n/160){
                if(i>n/2)break;
                cout<<"x "<<j<<" "<<time<<" "<<i*dx<<" "<<phi[i]<<" "<<z[i][R]<<" "
                    <<w[i]<<" "<<z[i][V]+rx[i]<<" "<<z[i][V]-rx[i]<<"\n";
            }
        }
    }
};
int main(){
    ios::sync_with_stdio(false);
    cout<<setprecision(16);
    int n,word,images,count;
    double eps,back,start,center;
    while(cin>>n>>eps>>word>>back>>images>>count>>start>>center){
        if(n<320||n%160)throw runtime_error("grid must be a multiple of 160");
        vector<double> psi(n+1);
        for(auto& p:psi)if(!(cin>>p))throw runtime_error("missing Cauchy data");
        Evolution sol(n,start,center);
        sol.setup(psi,eps,word,back,count);
        const int sub=max(1,int(ceil(.005/(.48*sol.dx))));
        double dt=.005/sub;
        int steps=lround((center+.10)/.005);
        for(int i=0;i<=steps;i++){
            sol.output(i,start+.005*i,images&&i%5==0);
            if(i<steps)for(int j=0;j<sub;j++)sol.step(dt);
        }
        cout<<"end\n";
    }
}
