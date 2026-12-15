// Spherical Einstein--Klein--Gordon, Lambda=3/7, m^2=2/7, 8 pi G=1.
// ./sign_flow N A out|in [ray_label [single|same|flip]]    N intervals per unit initial X
// See notes/sign-run.md. Each process emits one headerless CSV row.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

using std::abs;
constexpr double H2=1./7., M0=3./7.;
constexpr double I=1.2069003224378761753, I2=.98338081291272646363;
double f0(double r) { return 1-2*M0/r-H2*r*r; }
double x0(double r) {
    return 1.75*log(2*(r-1))-2.8*log(2*(2-r))+1.05*log((r+3)/4.5);
}
double radius(double x) {
    double a=1,b=2;
    for(int j=0;j<60;++j) {
        const double m=(a+b)/2;
        if(x0(m)<x) a=m; else b=m;
    }
    return (a+b)/2;
}
// Profiles have the same integrated energy. The two double pulses even
// have the same pointwise initial stress. Sign choices are made by x0.
int second_lobe=0;
double shape(double z) {
    if(!second_lobe) return abs(z)<1 ? exp(-z*z/(1-z*z)):0;
    double t=z<0?2*z+1:2*z-1;
    return abs(t)<1 ? (z<0?1:second_lobe)*exp(-t*t/(1-t*t)):0;
}
double fraction(double z) {
    if(z<=-1)return 0;
    if(z>=1)return 1;
    constexpr int n=4096;
    double h=(z+1)/n, sum=0;
    for(int j=0;j<=n;++j) {
        double v=shape(j*h-1);
        sum+=(j==0||j==n?1:(j%2?4:2))*v*v;
    }
    return sum*h/(3*I2);
}
// Natural spatial label dX=|d ell|/r. Only the first static block carries data.
double initial_speed(double X,double q) {
    if (X>.35 || q<.63 || q>.71) return 0;
    double r=1/q, z=10*x0(r);
    return 20*shape(z)*r/(I*sqrt(f0(r)));
}
struct Triplet {
    double q,a,p;
    Triplet operator+(Triplet o) const {return {q+o.q,a+o.a,p+o.p};}
    Triplet operator-(Triplet o) const {return {q-o.q,a-o.a,p-o.p};}
    Triplet operator*(double c) const {return {c*q,c*a,c*p};}
};
double norm(Triplet x) {return std::max({abs(x.q),abs(x.a),abs(x.p)});}

struct Initial {
    double q,s,m;
    Initial step(Initial d,double h) const {return {q+h*d.q,s+h*d.s,m+h*d.m};}
    Initial rhs(double X,double A2) const {
        double S=initial_speed(X,q), v=A2*S*S/4;
        return {s,q-3*m*q*q+q*q*q*v,-v*s};
    }
    Initial next(double X,double h,double A2) const {
        auto a=rhs(X,A2), b=step(a,h/2).rhs(X+h/2,A2);
        auto c=step(b,h/2).rhs(X+h/2,A2), d=step(c,h).rhs(X+h,A2);
        return step(a,h/6).step(b,h/3).step(c,h/3).step(d,h/6);
    }
};
// L=T-X, R=T+X. p denotes psi/A, with a regular linear limit at A=0.
struct State {
    Triplet y,l,r;
    double w;
};
struct Flux {
    Triplet mixed; // y_LR
    double wl,wr;
};
struct Node {
    State z;
    Flux flux;
};
Node node(State z,double A2) {
    const auto &y=z.y,&l=z.l,&r=z.r;
    double w=z.w, e=exp(2*y.a), t=H2*A2*y.p*y.p;
    double Y=1-t/2+y.q*w, C=2-t/2+3*y.q*w;
    double dl=y.p*l.q+y.q*l.p, dr=y.p*r.q+y.q*r.p;
    Triplet mixed={-e*y.q*C/4,-e*(C-1)/4-A2*dl*dr/2,-e*(1-Y-t)*y.p/4};
    auto mass=[&](Triplet a,Triplet b) {
        return A2*(Y*y.p*(a.q*y.p/2+y.q*a.p)-2*b.q*a.p*a.p/e);
    };
    return {z,{mixed,mass(l,r),mass(r,l)}};
}
double E(const State& z,double A2) {
    auto [y,l,r,w]=z;
    return -4*exp(-2*y.a)*l.q*r.q+H2-y.q*y.q*(1-H2*A2*y.p*y.p/2+y.q*w);
}
struct Integrated {
    Triplet dy,dl,dr,dy_alt;
    double dw,dw_alt;
    Integrated operator+(Integrated b) const {
        return {dy+b.dy,dl+b.dl,dr+b.dr,dy_alt+b.dy_alt,dw+b.dw,dw_alt+b.dw_alt};
    }
    Integrated operator*(double h) const {
        return {dy*h,dl*h,dr*h,dy_alt*h,dw*h,dw_alt*h};
    }
};
Integrated transport(const Node& west,const Node& south) {
    return {west.z.r,west.flux.mixed,south.flux.mixed,south.z.l,west.flux.wr,south.flux.wl};
}
double cubic(double a,double b,double da,double db,double t,double h) {
    return a+(b-a)*t*t*(3-2*t)+h*t*(1-t)*((1-t)*da-t*db);
}
int main(int argc,char** argv) {
    if(argc<4||argc>6) return 1;
    int N=std::stoi(argv[1]);
    double A=std::stod(argv[2]), A2=A*A;
    int dir=std::string(argv[3])=="out"?1:(std::string(argv[3])=="in"?-1:0);
    std::string profile=argc==6?argv[5]:"single";
    if(profile=="same")second_lobe=1;
    else if(profile=="flip")second_lobe=-1;
    else if(profile!="single")return 2;
    double label=argc>=5?std::stod(argv[4]):3./16;
    if(N<64||N>32768||!dir||!(A>=0&&A<=.08)||!(label>=-.125&&label<=.25)) return 2;
    double x=-dir*label, r0=radius(x), q=1/r0, target=dir>0?0:1.02;
    double delta=10*A2*I2/(I*I), m=M0+delta*fraction(10*x);
    Initial data={q,-dir*q*sqrt(1-2*m*q-H2*r0*r0),m};
    double h=1./N, maxE=0, alt=0, maxIter=0, finalM=0;
    int substeps=std::max(1,int(ceil(8192*h))), cap=N*6;
    std::vector<Node> grid[4];
    for(auto& row:grid) row.resize(cap+2);
    for(int j=0;j<=cap;++j) {
        auto& row=grid[j%4];
        auto& prev=grid[(j+3)%4];
        if(j>0) for(int k=0;k<substeps;++k)
            data=data.next((j-1+k/double(substeps))*h,h/substeps,A2);
        double S=initial_speed(j*h,data.q);
        if(j*h>=.35&&finalM==0) finalM=data.m;
        row[j]=node({{data.q,0,0},{-data.s/2,0,S/2},{data.s/2,0,S/2},-2*data.m},A2);
        maxE=std::max(maxE,abs(E(row[j].z,A2)));
        for(int i=j-1;i>=0;--i) {
            auto &west=prev[i], &south=row[i+1];
            auto f=transport(west,south);
            double beta=h/2;
            auto history=f*beta; // Trapezoid, then AM3, then AM4 on each characteristic.
            if(j-i>=2) {
                auto g=transport(grid[(j+2)%4][i],row[i+2]);
                if(j-i==2) {history=(f*8+g*(-1))*(h/12); beta=5*h/12;}
                else {
                    auto k=transport(grid[(j+1)%4][i],row[i+3]);
                    history=(f*19+g*(-5)+k)*(h/24); beta=9*h/24;
                }
            }
            auto apply=[&](Integrated b) {
                return node({west.z.y+b.dy,west.z.l+b.dl,south.z.r+b.dr,west.z.w+b.dw},A2);
            };
            auto sol=apply(f*h);
            for(int it=0;it<8;++it) {
                auto next=apply(history+transport(sol,sol)*beta);
                auto &a=sol.z,&b=next.z;
                double defect=std::max({norm(a.y-b.y),norm(a.l-b.l),norm(a.r-b.r),abs(a.w-b.w)});
                sol=next;
                if(defect<1e-13||it==7){maxIter=std::max(maxIter,defect);break;}
            }
            row[i]=sol;
            auto b=history+transport(sol,sol)*beta;
            alt=std::max({alt,norm(sol.z.y-(south.z.y+b.dy_alt)),abs(sol.z.w-south.z.w-b.dw_alt)});
            maxE=std::max(maxE,abs(E(sol.z,A2)));
            if(!std::isfinite(sol.z.y.q+sol.z.y.p+sol.z.y.a+sol.z.w)) return 3;
        }
        if(j>0&&dir*(row[0].z.y.q-target)<=0) {
            const auto &a=prev[0].z,&b=row[0].z;
            double lo=0,hi=1;
            for(int k=0;k<53;++k) {
                double t=(lo+hi)/2;
                if(dir*(cubic(a.y.q,b.y.q,a.r.q,b.r.q,t,h)-target)>0)lo=t;else hi=t;
            }
            double t=(lo+hi)/2;
            auto p=cubic(a.y.p,b.y.p,a.r.p,b.r.p,t,h);
            auto w=cubic(a.w,b.w,prev[0].flux.wr,row[0].flux.wr,t,h);
            double ql=cubic(a.l.q,b.l.q,prev[0].flux.mixed.q,row[0].flux.mixed.q,t,h);
            double qr=a.r.q*(1-t)+b.r.q*t;
            printf("%s,%.9g,%d,%.9g,%.9g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.9g,%.9g,%.9g\n",
                   argv[3],A,N,label,target,(j-1+t)*h,p,w,ql,qr,finalM,maxE,alt,maxIter);
            return 0;
        }
    }
    return 4;
}
