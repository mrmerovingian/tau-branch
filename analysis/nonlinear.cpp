// Spherical conformal scalar + qOS medium. Full mixed equations in the
// trapped patch, expressed as exact differences from a known static solution.
// See notes/nonlinear-equations.md and notes/nonlinear.md.
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <stdexcept>
#include <algorithm>
using namespace std;
constexpr double k=2.13,pi=3.14159265358979323846,D=4*pi/3;
double eps,e,h;
struct State{double a,l,z;}; // (R^2-y^2)/e, (sigma-log g)/e, chi/eps
inline State add(State x,double t,State b){return {x.a+t*b.a,x.l+t*b.l,x.z+t*b.z};}
inline State avg(State a,State b){return {(a.a+b.a)/2,(a.l+b.l)/2,(a.z+b.z)/2};}

double slope(double y){return k*(.5-2/(y*y*y))/(y*y);}
struct Base{double y,g;};  // g=-f, including when y is within roundoff of r_minus
Base step(Base b,double t){
    auto shift=[&](double d,Base c){return Base{b.y-d*c.g/2,b.g*exp(d*slope(c.y))};};
    Base u=shift(t/2,b),v=shift(t/2,u),w=shift(t,v);
    return {b.y-t*(b.g+2*u.g+2*v.g+w.g)/12,
            b.g*exp(t*(slope(b.y)+2*slope(u.y)+2*slope(v.y)+slope(w.y))/6)};
}
inline double correction(double R,double y,double p,State x,State dx){
    return (.5*dx.a-p*x.a/(R+y))/R;
}
inline double phi(double z){return tanh(sqrt(D)*eps*z)/(sqrt(D)*eps);}
inline State rhs(Base b, State x, State u, State v){
    const double y=b.y,g=b.g,p=-g*.5,yy=y*y,rr=yy+e*x.a,R=sqrt(rr);
    const double pu=correction(R,y,p,x,u),pv=correction(R,y,p,x,v);
    const double a=1/rr,c=1/yy,d2=-x.a*a*c,d4=d2*(a+c),d6=d2*(a*a+a*c+c*c);
    const double prod=p*(pu+pv)+e*pu*pv,w=phi(x.z),db=-D*w*w;
    const double df=expm1(e*x.l)/e,dfb=df+(1+e*df)*db;
    return { -g*.5*(df-3*k*(dfb*a*a+d4)),
        2*(prod*a+p*p*d2)+.5*g*(df*a+d2-9*k*(dfb*a*a*a+d6))-8*pi*u.z*v.z,
        -((p+e*pu)*v.z+(p+e*pv)*u.z)/R+.25*k*g*(1+e*dfb)*w*a*a*a };
}
// Prescribe w=psi/eps piecewise linear on each past ray and solve its
// constraint. Carry averaged increments, including tiny late derivatives.
struct Leg{
    double w,K=0,P=0;  // (R-y)/e, (R_i-p)/e
    State point(Base b) const{
        double R=b.y+e*K;
        return {K*(R+b.y),0,asinh(sqrt(D)*eps*w/R)/(sqrt(D)*eps)};
    }
    State advance(Base b,Base m,Base t,double dw){
        struct Rate{double K,P,a,z;};
        auto rate=[&](Base s,double d,Rate q){
            double r=K+d*q.K,p=P+d*q.P,R=s.y+e*r,ps=w+d*dw/h;
            double z=(dw/h-ps*(-s.g/2+e*p)/R)/sqrt(R*R+D*e*ps*ps);
            return Rate{p,slope(s.y)*p-4*pi*R*z*z,2*R*p-s.g*r,z};
        };
        Rate a=rate(b,0,{}),c=rate(m,h/2,a),d=rate(m,h/2,c),f=rate(t,h,d);
        K+=h*(a.K+2*c.K+2*d.K+f.K)/6;
        P+=h*(a.P+2*c.P+2*d.P+f.P)/6;
        w+=dw;
        return {(a.a+2*c.a+2*d.a+f.a)/6,0,(a.z+2*c.z+2*d.z+f.z)/6};
    }
};
struct Check{
    double error=0,scale=0;
    // Constraint evaluated without subtracting the O(1) static solution.
    void update(Base b,State x,State left,State right){
        State t=avg(left,right);
        double y=b.y,p=-b.g/2,R=sqrt(y*y+e*x.a),P=correction(R,y,p,x,t);
        double kinetic=4*pi*R*t.z*t.z;
        // A_ii/2 = (R_i^2-p^2)/e + R*(R_ii-y'')/e + K*y''
        double lhs=((right.a-left.a)/(2*h)-P*(2*p+e*P)-x.a*p*slope(y)/(R+y))/R;
        double rhs=slope(y)*P+t.l*(p+e*P)-kinetic;
        error=max(error,abs(lhs-rhs));
        scale=max({scale,abs(lhs),abs(rhs),kinetic});
    }
    double relative()const{return scale>0?error/scale:error;}
};
void record(double U,double v,Base b,State x,State du,State dv){
    double y=b.y,p=-b.g/2,R=sqrt(y*y+e*x.a),ph=phi(x.z),B=1-e*D*ph*ph;
    double r=R/sqrt(B),F=b.g*exp(e*x.l);
    double Pu=correction(R,y,p,x,du),Pv=correction(R,y,p,x,dv);
    double Ru=p+e*Pu,Rv=p+e*Pv,Ju=Ru+D*e*R*ph*du.z,Jv=Rv+D*e*R*ph*dv.z;
    double m=R*.5*(1+4*Ru*Rv/F),mj=r*.5*(1+4*Ju*Jv/F);
    double inv=1/(R*R*R);
    double W=sqrt(48.)*B*(m*inv-2*k*B*inv*inv-8*pi/3*e*du.z*dv.z/F);
    if(!(B>0 && R>0 && F>0 && isfinite(W) && isfinite(mj)))throw runtime_error("loss of regular patch");
    cout<<U<<' '<<v<<' '<<eps*ph<<' '<<eps*du.z<<' '<<eps*dv.z<<' '<<F<<' '
        <<r<<' '<<e*x.a/(R+y)<<' '<<e*x.l<<' '<<Ru<<' '<<Rv<<' '<<-2*Rv/F<<' '
        <<m<<' '<<mj<<' '<<2*log10(abs(W))<<' '<<Pu<<' '<<Pv<<'\n';
}
// Independent mass balance on U=0, last 100 units of v. Accumulate the
// flux with the trapezoid rule at every step, including both end points.
struct Balance{
    double start=0,total=0,last=0;
    void sample(int j,int m,Base b,State x,State du,State dv){
        double y=b.y,p=-b.g/2,R=sqrt(y*y+e*x.a),ph=phi(x.z),B=1-e*D*ph*ph;
        double F=b.g*exp(e*x.l);
        double Ru=p+e*correction(R,y,p,x,du),Rv=p+e*correction(R,y,p,x,dv);
        double mass=R*.5*(1+4*Ru*Rv/F)+k*B/(2*R*R*R);
        double flux=-8*pi*R*R*Ru*e*dv.z*dv.z/F-k*D*B*ph*e*dv.z/(R*R*R);
        if(j==m-lround(100/h))start=mass;
        else total+=.5*h*(last+flux);
        last=flux;
        if(j==m)cerr<<setprecision(15)<<abs(mass-start-total)/max(1.,abs(mass-start))<<' ';
    }
};
int main(int argc,char**argv)try{
    // h, width, duration, epsilon, optional zero/negative source sign
    if(argc!=6 && argc!=7)return 2;
    // The optional "cuts" mode emits transverse data for the weak-extension study.
    const bool cuts=argc==7 && string(argv[6])=="cuts";
    h=stod(argv[1]);int n=lround(stod(argv[2])/h),m=lround(stod(argv[3])/h);
    eps=stod(argv[4]);e=eps*eps;double sign=stod(argv[5]);
    int stride=lround(10/h),mapU=lround(1/h),mapV=lround(2/h);
    if(!(n>=4 && m*h>100 && e>0 && stride>0))return 2;
    vector<Base> bg(2*(n+m)+1);
    double y=1.59;
    bg[2*n]={y,k/y-1-k/pow(y,4)};
    for(int j=2*n+1;j<=2*(n+m);j++)bg[j]=step(bg[j-1],h/2);
    for(int j=2*n-1;j>=0;j--)bg[j]=step(bg[j+1],-h/2);
    auto read=[&](){double a;if(!(cin>>a))throw runtime_error("incomplete edge");return sign*a;};
    vector<State> row(m+1),dv(m),prev(m+1);
    Leg left{read()},bottom=left;
    row[0]=left.point(bg[0]);
    for(int j=0;j<m;j++){
        dv[j]=left.advance(bg[2*j],bg[2*j+1],bg[2*j+2],read());
        row[j+1]=left.point(bg[2*j+2]);
    }
    if(read()!=bottom.w)throw runtime_error("inconsistent corner");
    cout<<setprecision(17);
    Check cu,cv,lateU,lateV;Balance balance;
    vector<bool> select(m+1);
    if(cuts)for(int time:{300,600,830,1440})if(lround(time/h)<=m)select[lround(time/h)]=true;
    for(int i=0;i<n;i++){
        State old=row[0],du=bottom.advance(bg[2*i],bg[2*i+1],bg[2*i+2],read()-bottom.w);
        row[0]=bottom.point(bg[2*i+2]);
        bool report=(i+1==n || n-i-1==lround(16/h) || n-i-1==lround(32/h));
        bool chart=n*h==64 && h==.05 && sign==1 && eps<.01 &&
                   (n-i-1)*h<=60 && (n-i-1)%mapU==0;
        State firstU,firstV;
        for(int j=0;j<=m;j++){
            int t=2*(i+j);
            State edge=du;
            if(i>0 && (j%stride==0)){
                cu.update(bg[t],old,prev[j],edge);
                if(j*h>=1600)lateU.update(bg[t],old,prev[j],edge);
            }
            bool monitor=(i+1==n && j>=m-lround(100/h));
            bool save=cuts ? ((n-i-1)*h<=32 && (n-i-1)*h>=14 && i>0 && select[j])
                           : (report && j%stride==0) || (chart && j*h<=200 && j%mapV==0);
            if(j==m){
                State u=add(edge,.5,add(edge,-1,prev[j]));
                State v=add(dv[m-1],.5,add(dv[m-1],-1,dv[m-2]));
                if(save)record((i+1-n)*h,j*h,bg[t+2],row[j],u,v);
                if(monitor)balance.sample(j,m,bg[t+2],row[j],u,v);
                prev[j]=edge;break;
            }
            State incoming=dv[j],s={};
            for(int pass=0;pass<3;pass++){
                State mid=add(add(old,h,avg(edge,incoming)),h*h/4,s);
                s=rhs(bg[t+2],mid,add(edge,h/2,s),add(incoming,h/2,s));
            }
            du=add(edge,h,s);dv[j]=add(incoming,h,s);
            if(save && j==0){firstU=add(edge,.5,add(edge,-1,prev[j]));firstV=dv[0];}
            if(!cuts && (report || chart) && j==1)
                record((i+1-n)*h,0,bg[t],row[0],firstU,add(firstV,.5,add(firstV,-1,dv[1])));
            if((save && j>0) || monitor){
                State u=add(edge,.5,add(edge,-1,prev[j])),v=avg(dv[j-1],dv[j]);
                if(save)record((i+1-n)*h,j*h,bg[t+2],row[j],u,v);
                if(monitor)balance.sample(j,m,bg[t+2],row[j],u,v);
            }
            if(j>0 && (report || (i+1)%stride==0)){
                cv.update(bg[t+2],row[j],dv[j-1],dv[j]);
                if(j*h>=1600)lateV.update(bg[t+2],row[j],dv[j-1],dv[j]);
            }
            prev[j]=edge;old=row[j+1];row[j+1]=add(old,h,du);
        }
    }
    cerr<<setprecision(15)<<cu.relative()<<' '<<cv.relative()<<' '
        <<lateU.relative()<<' '<<lateV.relative()<<'\n';
}catch(const exception&err){cerr<<err.what()<<'\n';return 1;}
