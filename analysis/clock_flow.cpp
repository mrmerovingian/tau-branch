// 8 pi G=1. Physical double-null evolution with an independent clock parameter.
// clock_flow <N> in|out <A> single|same|flip
// Headerless track for the fixed proper-time window. See notes/clock-run.md.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>
using std::abs;
constexpr double M0=3./7., H2=1./7., I=1.2069003224378761753, J=.98338081291272646363;
constexpr int bins=256;
struct Vec {
    double r,p,w;  // r, metric log factor p, w = r phi / A
    Vec operator+(Vec b)const{return {r+b.r,p+b.p,w+b.w};}
    Vec operator-(Vec b)const{return {r-b.r,p-b.p,w-b.w};}
    Vec operator*(double k)const{return {r*k,p*k,w*k};}
};
double norm(Vec a){return std::max({abs(a.r),abs(a.p),abs(a.w)});}
double f(double r,double m=M0){return 1-2*m/r-H2*r*r;}
double x0(double r){
    return 1.75*log(abs(2*(r-1)))-2.8*log(abs(2*(r-2)))+1.05*log((r+3)/4.5);
}
double outer(double m){
    double a=1.6,b=2.;
    if(f(a,m)<=0)throw std::domain_error("no outer root in range");
    for(int j=0;j<64;++j){
        double mid=(a+b)/2;
        if(f(mid,m)>0)a=mid;else b=mid;
    }
    return (a+b)/2;
}
double bump(double t){return abs(t)<1?exp(-t*t/(1-t*t)):0.;}
struct Setup {
    bool inside;
    int profile;
    double a2;
    double speed(double r)const{
        if(r<1.48||r>1.52)return 0;
        double z=10*x0(r);
        return 20*(profile==0?bump(z):bump(2*z+1)+profile*bump(2*z-1))/(I*sqrt(f(r)));
    }
    bool vacuum=false;
    Vec rhs(Vec z)const{
        double s=vacuum?0:speed(z.r);
        return {z.p,(1-z.p*z.p-3*H2*z.r*z.r-a2*s*s/2)/(2*z.r),0};
    }
    Vec startStep(Vec z,double h)const{
        auto k1=rhs(z),k2=rhs(z+k1*(h/2)),k3=rhs(z+k2*(h/2)),k4=rhs(z+k3*h);
        return z+(k1+(k2+k3)*2+k4)*(h/6);
    }
};
struct Node {
    Vec y,l,r,d;  // y, y_L, y_R, y_LR
    double jl,jr; // incoming and outgoing null focusing source
    double bl,br; // separate integrals of the focusing equations
};
Node solve(Vec y,Vec l,Vec r,double a2){
    const double e=exp(2*y.p), q=1/y.r, phi=y.w*q;
    double u=H2*(3+a2*phi*phi);
    double vl=(l.w-phi*l.r)*q,vr=(r.w-phi*r.r)*q;
    double rr=e*(y.r*u-q)/4-q*l.r*r.r;
    double pp=q*q*(e/4+l.r*r.r)-a2*vl*vr/2;
    double ww=rr*phi-H2*e*y.w/2;
    double f0=-a2*y.r/(2*e);
    return {y,l,r,{rr,pp,ww},f0*vl*vl,f0*vr*vr,0,0};
}
// Integrate y along L; compare with a separate step along R.
// In particular both constraints are diagnostics, not evolution equations.
struct Flow {
    Vec y,l,r,other;
    double bl,br;
    Flow operator+(const Flow& v)const{
        return {y+v.y,l+v.l,r+v.r,other+v.other,bl+v.bl,br+v.br};
    }
    Flow operator*(double t)const{return {y*t,l*t,r*t,other*t,bl*t,br*t};}
};
Flow source(const Node& south,const Node& west){
    return {south.l,west.d,south.d,west.r,south.jl,west.jr};
}
struct Edge {Vec y,r;};
template<class V>
V cubic(V y,V z,V dy,V dz,double a,double h){
    return y+(z-y)*(a*a*(3-2*a))+(dy*(1-a)-dz*a)*(h*a*(1-a));
}
using Row=std::vector<Node>;
Edge along(const Row& row,int off,double L,double h){
    double w=L/h;
    int i=int(floor(w));
    if(i<0||off+i+1>=int(row.size()))throw std::out_of_range("clock outside grid");
    auto &a=row[off+i],&b=row[off+i+1];
    return {cubic(a.y,b.y,a.l,b.l,w-i,h),cubic(a.r,b.r,a.d,b.d,w-i,h)};
}
// Integrate geodesic in increasing R. Vec stores L, proper time, log(dR/dtau).
Vec geoSlope(Edge e,double lp){
    return {exp(-2*(e.y.p+lp)),exp(-lp),-2*e.r.p};
}
Vec geostep(const Row& west,const Row& row,int off,Vec g,double h){
    auto mid=[&](Vec m){
        auto a=along(west,off,m.r,h), b=along(row,off,m.r,h);
        return geoSlope({cubic(a.y,b.y,a.r,b.r,.5,h),
            (b.y-a.y)*(1.5/h)-(a.r+b.r)*.25},m.w);
    };
    auto k1=geoSlope(along(west,off,g.r,h),g.w);
    auto k2=mid(g+k1*(h/2));
    auto k3=mid(g+k2*(h/2));
    auto t=g+k3*h;
    auto k4=geoSlope(along(row,off,t.r,h),t.w);
    return g+(k1+(k2+k3)*2+k4)*(h/6);
}
struct Trace {
    double ts,L,R,r,x,phi,rl,rr,redshift;
    Trace operator+(const Trace& b) const{
        return {ts+b.ts,L+b.L,R+b.R,r+b.r,x+b.x,phi+b.phi,rl+b.rl,rr+b.rr,redshift+b.redshift};
    }
    Trace operator*(double t) const{
        return {ts*t,L*t,R*t,r*t,x*t,phi*t,rl*t,rr*t,redshift*t};
    }
};
Trace atTime(const std::vector<Trace>& path,double t){
    auto hi=std::lower_bound(path.begin(),path.end(),t,
        [](const Trace& a,double b){return a.ts<b;});
    if(hi-path.begin()<2||path.end()-hi<2)throw std::runtime_error("short track");
    Trace z{};
    for(int i=-2;i<2;++i){
        double w=1;
        for(int j=-2;j<2;++j)if(j!=i)w*=(t-hi[j].ts)/(hi[i].ts-hi[j].ts);
        z=z+hi[i]*w;
    }
    return z;
}
int main(int argc,char** argv){
    if(argc!=5)return 1;
    int N=std::stoi(argv[1]); bool in=std::string(argv[2])=="in";
    double A=std::stod(argv[3]);
    std::string kind=argv[4];
    if((!in&&std::string(argv[2])!="out")||!(0<=A&&A<=.105)||N<128||N>8192)return 2;
    int mode=kind=="same"?1:(kind=="flip"?-1:0);
    if((!mode&&kind!="single")||(mode&&A>.08))return 2;
    Setup run{in,mode,A*A};
    double h=1./N, mass=M0+10*A*A*J/(I*I);
    double lo=in?.39549003100517:4.58994556542981;
    double hi=in?.42564941378377:5.00495552589531;
    Vec clock{0,0,in?2.12117800758553:-.13817347566966};
    Vec init{in?1.:outer(mass),0,0};
    // Keep the far corner on the physical side of expanding infinity.
    int off=int(3.3*N), cap=int((in?.11:(A>=.10?2.87:3.38))*N);
    Row grid[4];
    for(auto& row:grid)row.resize(off+cap+1);
    double foc=0,alt=0,defect=0,err=0;
    double at_lo=0,at_hi=0;
    std::vector<Trace> path;
    const int sub=std::max(1,int(ceil(16384*h)));
    auto left=run; left.vacuum=true;
    std::vector<Vec> negative(cap+1);
    negative[0]=init;
    for(int j=1;j<=cap;++j){
        Vec state=negative[j-1];
        for(int a=0;a<sub;++a)state=left.startStep(state,-h/sub);
        negative[j]=state;
    }
    for(int j=-cap;j<=off;++j){
        Row& row=grid[(j+4*cap)%4];
        const Row& prev=grid[(j+4*cap+3)%4];
        if(j<=0)init=negative[-j];
        else for(int a=0;a<sub;++a)init=run.startStep(init,h/sub);
        double x=(init.r>1.1&&init.r<1.89)?x0(init.r):0;
        if(j>0&&init.p*(in?1:-1)<=0)throw std::runtime_error("turning point before clock window");
        double pulse=j>0?run.speed(init.r):0;
        const int base=off-j;
        row[base]=solve({init.r,0,0},{-init.p/2,0,pulse/2},{init.p/2,0,pulse/2},A*A);
        row[base].bl=-init.p/2;row[base].br=init.p/2;

        for(int i=base+1;i<=off+cap;++i){

            const auto &south=row[i-1], &west=prev[i];
            auto g=source(south,west);
            Flow past=g*(h/2); double b=h/2;
            if(i-base>=2){
                auto g1=source(row[i-2],grid[(j+4*cap+2)%4][i]);
                if(i-base==2){past=(g*8+g1*(-1))*(h/12);b=5*h/12;}
                else{
                    auto g2=source(row[i-3],grid[(j+4*cap+1)%4][i]);
                    past=(g*19+g1*(-5)+g2)*(h/24);b=9*h/24;
                }
            }
            auto apply=[&](Flow inc){
                return solve(south.y+inc.y,west.l+inc.l,south.r+inc.r,A*A);
            };
            Node sol=apply(g*h);
            for(int it=0;it<9;++it){
                auto next=apply(past+source(sol,sol)*b);
                auto d=std::max({norm(next.y-sol.y),norm(next.l-sol.l),norm(next.r-sol.r)});
                sol=next;
                if(d<2e-13||it==8){defect=std::max(defect,d);break;}
            }
            auto inc=past+source(sol,sol)*b;
            sol.bl=south.bl+inc.bl;
            sol.br=west.br+inc.br;
            row[i]=sol;
            double t=exp(-2*sol.y.p);
            foc=std::max({foc,abs(t*sol.l.r-sol.bl),abs(t*sol.r.r-sol.br)});
            alt=std::max(alt,norm(sol.y-(west.y+inc.other)));
            if(!std::isfinite(sol.y.p+sol.y.r+sol.y.w)||sol.y.r<=0)return 3;
        }
        if(j<=0)continue;
        clock=geostep(prev,row,off,clock,h);
        auto e=along(row,off,clock.r,h);
        int it=off+int(floor(clock.r/h));
        double m=clock.r/h-floor(clock.r/h);
        auto &a=row[it],&b=row[it+1];
        double rl=(1-m)*a.l.r+m*b.l.r;
        path.push_back({clock.p,clock.r,j*h,e.y.r,x,e.y.w/e.y.r,rl,e.r.r,exp(clock.w)});
        if(clock.p>hi&&at_hi==0)at_hi=j;
        if(clock.p>lo&&at_lo==0)at_lo=j;
        if(at_hi&&j>=at_hi+3)break;
    }
    if(!at_hi||!at_lo)return 4;
    // Last ray may still be in the pulse or in the initial vacuum.
    double expected=0;
    if(init.r<1.48)expected=M0;
    else if(init.r>1.52)expected=mass;
    else {
        const int n=4096;
        double dx=(std::clamp(10*x0(init.r),-1.,1.)+1)/n;
        double sum=0;
        for(int i=0;i<=n;i++){
            double t=dx*i-1;
            double b=mode?bump(2*t+1)+mode*bump(2*t-1):bump(t);
            sum+=(i==0||i==n?1:(i%2?4:2))*b*b;
        }
        expected=M0+10*A*A*dx*sum/(3*I*I);
    }
    double ms=init.r*(1-H2*init.r*init.r-init.p*init.p)/2;
    err=abs(ms-expected);
    for(int i=0;i<=bins;++i){
        double t=lo+(hi-lo)*i/bins;
        auto v=atTime(path,t);
        printf("%s,%s,%.8g,%d,%d,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.8g,%.8g,%.8g,%.8g\n",
            argv[2],argv[4],A,N,i,t,v.L,v.R,v.r,v.x,v.phi,v.rl,v.rr,v.redshift,foc,alt,defect,err);
    }
}
