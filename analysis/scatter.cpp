// Characteristic evolution from the falling surface through the two static
// patches of qOS. The only launch data are from the pre-bounce experiment.
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <cmath>
#include <vector>
#include <fstream>
#include <stdexcept>
using namespace std;
constexpr double k=2.13;
const double c0=1.5*sqrt(k);
struct Star{double x,v;};
double A(double x){return cbrt(1+x*x);}
double beta(double x){return sqrt(k)*x/(A(x)*A(x));}
Star add(Star a,double b,Star d){return {a.x+b*d.x,a.v+b*d.v};}
Star rate(Star a,bool eta){
    double s=eta?A(a.x):1+beta(a.x);
    return {c0*s,s/(1-beta(a.x))};
}
Star step(Star a,double h,bool eta=false){
    auto t=rate(a,eta),u=rate(add(a,h/2,t),eta),v=rate(add(a,h/2,u),eta),w=rate(add(a,h,v),eta);
    return add(add(add(add(a,h/6,t),h/3,u),h/3,v),h/6,w);
}
double f(double r){return 1-k/r+k/(r*r*r*r);}
double dy(double r){return f(r)*.5;}
double radius(double r,double h){
    double a=dy(r),b=dy(r+h*a/2),c=dy(r+h*b/2),d=dy(r+h*c);
    return r+h*(a+2*b+2*c+d)/6;
}
struct Trace{
    vector<double> X,field;
    Trace(const char* path){
        ifstream file(path);
        double eta,y;
        Star s{0,0};double now=0;
        while(file>>eta>>y){
            int n=max(1,int(ceil(abs(eta-now)*4000)));
            for(int i=0;i<n;i++)s=step(s,(eta-now)/n,true);
            now=eta;X.push_back(s.x);field.push_back(y);
        }
        if(X.size()<10)throw runtime_error("missing boundary data");
    }
    double value(Star s) const{
        if(s.x<=X.front())return 0;
        int j=lower_bound(X.begin(),X.end(),s.x)-X.begin();
        if(j>=int(X.size()))throw runtime_error("outside surface trace");
        double t=(s.x-X[j-1])/(X[j]-X[j-1]);
        return field[j-1]*(1-t)+field[j]*t;
    }
};
// u=0 in the trapped region is the outgoing ray through r=1.59 at v=0.
Star match(){
    Star s{0,0};double r=1.59;
    for(int j=0;j<10000;j++){
        Star t=step(s,-.0001,true);
        double q=radius(r,t.v-s.v);
        if(A(t.x)>q){
            double l=-.0001,b=0;
            for(int i=0;i<45;i++){
                double mid=(l+b)/2;
                Star p=step(s,mid,true);
                if(A(p.x)>radius(r,p.v-s.v))l=mid;else b=mid;
            }
            return step(s,b,true);
        }
        r=q;s=t;
    }
    throw runtime_error("surface not found");
}
struct Field{
    double psi=0,inc=0;
};
int main(int argc,char**argv)try{
    // step size, end time, tabulated source, potential multiplier, buffer
    // With an extra width argument export characteristic data for nonlinear.cpp.
    if(argc!=6 && argc!=7)return 2;
    bool export_edges=argc==7;
    double h=stod(argv[1]),end=stod(argv[2]),mult=stod(argv[4]),pad=stod(argv[5]);
    Trace trace(argv[3]);
    Star a{0,0};
    for(int j=0;j<10400;j++)a=step(a,-.0001,true);
    Star b=match();
    double v0=export_edges?-1.:a.v;
    int j0=lround(-v0/h),length=export_edges?lround(stod(argv[6])/h):0;
    if(export_edges && (length<1 || abs(j0*h+v0)>1e-9 || abs(round(end/h)*h-end)>1e-9))
        throw runtime_error("unaligned edges");
    cout<<setprecision(17);
    int n=ceil((end-v0)/h),m=n+ceil(pad/h);
    vector<Field> field(n+1),eh;
    for(int sector=0;sector<2;sector++){
        Star s=sector?b:a;
        double r=A(s.x);
        // Tabulate r(d), d=v-u. Outgoing rays with d << 0 approach r_+.
        vector<double> coeff(n+m+3);
        for(int dir:{-1,1}){
            double y=sector?1.59:r;
            if(export_edges && !sector)
                for(int j=0;j<100;j++)y=radius(y,(v0-a.v)/100);
            if(sector){
                int nr=100;
                for(int j=0;j<nr;j++)y=radius(y,v0/nr);
            }
            for(int j=0;j<=(dir>0?n:m+1);j++){
                double z=1/(y*y*y),lapse=abs(f(y));
                if(lapse<2.e-13 && (dir<0||sector))lapse=0;
                double w=h*h*mult*lapse*k*(z-5*z*z)/16;
                coeff[m+1+dir*j]=w;
                y=radius(y,dir*h);
            }
        }
        vector<Star> curve(m+1);curve[0]=s;
        for(int j=1;j<=m;j++)curve[j]=step(curve[j-1],h);
        for(int i=0;i<m;i++){
            int u=sector?m-i:i, next=sector?u-1:u+1;
            if(export_edges && sector && u<=length){
                if(u==length){
                    cout<<field.at(j0).psi<<'\n';
                    for(int j=1;j<=lround(end/h);j++)cout<<field.at(j0+j).inc<<'\n';
                }
                cout<<field.at(j0).psi<<'\n';
            }
            double base=trace.value(curve[next]);
            double edge=(.5*(curve[u].v+curve[next].v)-v0)/h;
            // The new incoming difference is carried separately to avoid
            // subtracting nearly equal field values on the inner ray.
            int start=max(0,u-int(560/h));
            // The buffer can be longer than the zero-potential strip.
            // Such a row contains no field vertex, even at its left end.
            if(start>n)continue;
            int stop=sector?min(n,u+int(440/h)):n;
            // psi at each row start equals the surface source plus the
            // already integrated incoming field in the zero-kernel strip.
            if(!sector && start>0)base=field.at(start).psi+(base-trace.value(curve[u]));
            else if(sector && start>0)base=field.at(start).psi;
            field.at(start).psi=base;
            int shift=m+1-u+sector;
            for(int j=start;j<stop;j++){
                double w=coeff[j+shift];
                if(j<edge)w*=clamp(j+1-edge,0.,1.);
                Field& dest=field[j+1];
                dest.inc-=2*w/(1+w)*(base+dest.psi);
                base+=dest.inc;
                dest.psi=base;
            }
        }
        if(export_edges && sector){cout<<field.at(j0).psi<<'\n';return 0;}
        // The interior pass skips cells with zero kernel far behind the
        // scattering region. Reconstruct the common field from the incoming
        // differences at the final u, including that part of each row.
        if(sector){
            long double total=field[0].psi;
            for(int j=1;j<=n;j++){total+=field[j].inc;field[j].psi=double(total);}
        }else eh=field;
    }
    cout<<setprecision(17);
    for(int j=1;j<=n;j++)
        cout<<v0+(j-.5)*h<<' '<<eh[j].psi-eh[j].inc*.5<<' '<<eh[j].inc/h
            <<' '<<field[j].psi-field[j].inc*.5<<' '<<field[j].inc/h<<'\n';
}catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
