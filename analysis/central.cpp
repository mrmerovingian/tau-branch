// Cauchy interior and characteristic exterior, coupled at each RK stage.
// Compile this file alone. All matter rates are shared with the transit study.
#define TAU_CORE_ONLY
#include "transit.cpp"
#include <array>
constexpr double D0=chi/6, rootD=2.04665341589297698;
struct Ray {double R,w,l=0;};              // Einstein radius, R*chi_scalar/alpha
struct Flux {double g,j,l=0;};             // d(R,w)/d eta on an outgoing characteristic
struct Diagnostics {
    double b=0,sigma=0,rim=0,mass=0,massRate=0,gap=0,err=0,nullErr=0,reflection=0;
};
struct Stage {
    Grid grid,tag;
    vector<Flux> beam;
    double path[3]{};
    Stage(int n,int m):grid(n),tag(n),beam(m){}
};
struct State {
    Grid grid,tag;
    vector<Ray> beam; // index 0 is the null data surface, newest index at the star
    double path[3]={-1,-1,-1};
    State(int n,int m):grid(n),tag(n),beam(m){}
};
double scalar(double f){
    double z=rootD*amp*f;
    if(abs(z)<1e-3)return f*(1+z*z*(1./3+z*z/5));
    return atanh(z)/(rootD*amp);
}
double physical(double u){
    double z=rootD*amp*u;
    if(abs(z)<1e-3)return u*(1-z*z*(1./3-2*z*z/15));
    return tanh(z)/(rootD*amp);
}
Ray surface(const Cell& s){
    double R=s.A*sqrt(1-D0*sq(amp*s.f));
    return {R,R*scalar(s.f)};
}
double interp(const Grid& y,double a,double Cell::*key){
    double u=min(1.,abs(a))*N;
    int j=min(N-1,int(u));
    return y[j].*key+(u-j)*(y[j+1].*key-y[j].*key);
}
// Propagate the part of the Cauchy data inside the bounce mask on the SAME
// dynamical geometry. It is a linear decomposition, not a second stress tensor.
void mark(State& y,double w){
    for(int i=0;i<=N;i++){
        double a=double(i)/N,t=clamp((a-w)/.04,0.,1.);
        double M=1-cube(t)*(10-15*t+6*sq(t)),der=-30*sq(t)*sq(1-t)/.04;
        Cell& z=y.grid[i];Cell& q=y.tag[i];
        q.f=M*z.f;q.in=M*z.in+der*z.f/z.L;q.out=M*z.out-der*z.f/z.L;
    }
}
void tagRates(State& y,Stage& f,double factor){
    auto& z=y.tag;auto& s=y.grid[N];
    z[N].in=-(s.h+gammaR(s,1)/s.A)*z[N].f;
    z[0].out=z[0].in;
    for(int i=0;i<=N;i++){
        Cell& h=y.grid[i];Cell& v=z[i];Cell& g=f.tag[i];
        double x=double(i)/N,r=x*h.A,G=gammaR(h,x);
        double di=deriv<&Cell::in,1>(z,i,true)/h.L,doo=deriv<&Cell::out,-1>(z,i,true)/h.L;
        double curvature=stress(h,x,true,0,0,0).trace;
        double a=2*(i?G*grad(v)/r:.5*(di-doo))-2*h.h*piF(v)-curvature*v.f/6;
        g.f=factor*piF(v);
        g.in=factor*(di+a-h.l*v.in);
        g.out=i?factor*(-doo+a-h.l*v.out):g.in;
    }
}
// At the change of coordinates compute F=-2 sigma R_U on the existing null
// row. q=1/sigma follows its radial constraint; the scalar is not reinitialized.
void convert(State& y,int last,int first,double factor){
    auto& s=y.grid[N];
    double bs=1-D0*sq(amp*s.f);
    double q=(gammaR(s,1)-s.A*s.h+D0*s.A*sq(amp)*s.f*s.out/bs)/(sqrt(bs)*factor);
    for(int i=last-1;i>=first;i--){
        auto& z=y.beam;
        double R=z[i].R,Rp=z[i+1].R;
        double delta=4*pi*sq(amp)*.5*(R+Rp)*sq(z[i].w/R-z[i+1].w/Rp)/(R-Rp);
        q*=exp(-delta);
        double du=i==last-1?(3*z[i+1].R+10*R-18*z[i-1].R+6*z[i-2].R-z[i-3].R)/(12*step)
            :(z[i-2].R-8*z[i-1].R+8*z[i+1].R-z[i+2].R)/(12*step);
        if(!(du<0&&q>0))throw runtime_error("regular map unavailable");
        z[i].l=log(-2*du/q);
    }
}
double testDrive(double eta,double cut,int challenge){
    // The disturbance is outside the region on which a causal result is reported.
    double x=(eta-cut)/.02;
    if(!challenge || x<=0 || x>=1)return 0;
    return challenge*100*sq(sq(sin(pi*x)));
}
struct Strip {
    vector<double> coeff,integral;
    Strip(int m):coeff(m),integral(m){}
    void solve(State& y,Stage& f,int last,double eta,double factor,Diagnostics* diag){
        Cell& s=y.grid[N];
        const Ray surf=surface(s);
        const double B0=sq(surf.R/s.A),root=sqrt(B0),a2=amp*amp;
        const double G=gammaR(s,1),p=s.A*s.h;
        const double b=G-p+D0*s.A*a2*s.f*s.out/B0;
        if(!(b>0&&root>0))throw runtime_error("outgoing chart limit");
        const double lapse=root*factor/b;
        const double gc=.5*factor*root*(p+G),slope=-.5*factor*D0*s.A*a2*s.f/root;
        const double w0=surf.w/surf.R;
        // g and j are affine in the unknown incident scalar characteristic I.
        // The ray at the stellar surface determines the two starting values.
        double R=surf.R,u=w0,phi=s.f,B=B0,sigma=lapse;
        double g=gc,j=gc*w0,dg=slope,dj=slope*w0+.5*factor*s.A/root;
        double gap=1e30;
        for(int i=last;i>=0;i--){
            const auto& ray=y.beam[i];
            double r=ray.R,dr=r-R;
            if(dr==0 && i==last){
                f.beam[i]={g,j};coeff[i]=dg;integral[i]=dj;continue;
            }
            if(!(dr>0 && isfinite(dr)))throw runtime_error("ray crossing at "+to_string(eta));
            gap=min(gap,dr);
            double v=ray.w/r,z=physical(v),Bs=1-D0*a2*z*z,mid=.5*(R+r);
            double deltaLog=4*pi*mid*a2*sq(v-u)/dr;
            double sig=sigma*(deltaLog<1e-6?1+deltaLog*(1+deltaLog/2):exp(deltaLog));
            // Exact integral of 1 - 3*k*B/R^4 for frozen sigma and B.
            double sm=.5*(sigma+sig),Bm=.5*(B+Bs);
            double wt=1-k*Bm*(R*R+r*R+r*r)/(cube(R)*cube(r));
            double gn=(R*g+.5*sm*dr*wt)/r,dgn=R*dg/r;
            double mean=.5*(u+v);
            j+=mean*(gn-g)-.25*k*sm*Bm*(phi+z)*dr/(cube(mid)*sq(mid));
            dj+=mean*(dgn-dg);
            R=r;u=v;g=gn;dg=dgn;phi=z;B=Bs;sigma=sig;
            f.beam[i]={g,j};coeff[i]=dg;integral[i]=dj;
        }
        if(!(dj>0 && isfinite(dj)))throw runtime_error("singular matching");
        double incident=.5*drive(eta);
        s.in=(incident-j)/dj;
        for(int i=0;i<=last;i++){
            f.beam[i].g+=s.in*coeff[i];f.beam[i].j+=s.in*integral[i];
        }
        if(diag){
            double delta=(incident-u*f.beam[0].g)/R;
            double dv=factor/s.A;
            diag->b=b;diag->sigma=sigma;diag->rim=R;
            diag->mass=.5*R*(1-2*f.beam[0].g/sigma)+.5*k*B/cube(R);
            diag->massRate=(4*pi*a2*sq(R*delta)+W(s.v)*sq(dv))/sigma
                           -k*D0*B*a2*phi*delta/cube(R);
            diag->gap=gap;
            diag->reflection=(gc+slope*s.in)*w0+.5*factor*s.A*s.in/root-incident;
            if(last>1){
                auto r=y.beam[last-1],q=y.beam[last-2];
                double d1=r.R-surf.R,d2=q.R-surf.R;
                double deriv=((r.w/r.R-w0)*d2/d1-(q.w/q.R-w0)*d1/d2)/(d2-d1);
                diag->err=abs(s.out+deriv*root*B0*b);
            }
        }
    }
};
struct Diamond {
    vector<double> coeff,integral,logcoef;
    double taper=0,cut,edge;
    int mode,edgeIndex;
    Diamond(int m,int mode,double cut,double U):coeff(m),integral(m),logcoef(m),cut(cut),edge(U),mode(mode){
        edgeIndex=lround((1.1+edge)/step);
    }
    void solve(State& y,Stage& f,int last,int firstBeam,double eta,double dt,double x,Diagnostics* diag){
        const double A=scale(x),a2=sq(amp);
        auto& s=y.grid.back();
        double Bs=1-D0*a2*sq(s.f),root=sqrt(Bs),G=gammaR(s,1),p=s.A*s.h;
        double b=G-p+D0*s.A*a2*s.f*s.out/Bs;
        double q=b/(root*A),R=root*s.A,u=scalar(s.f),phi=s.f,B=Bs,F=Bs*sq(A);
        double gc=.5*A*root*(p+G),slope=-.5*A*D0*s.A*a2*s.f/root;
        // Track two coefficients along a constant eta ray. The unknown is s.in.
        double g=gc,j=gc*u,dg=slope,dj=dg*u+.5*A*s.A/root;
        double logv=sqrt(k)*x/sq(A),dl=-D0*A*a2*s.f/B;
        double gap=1e30,err=0;
        for(int i=last;i>=firstBeam;i--){
            const double du=(i==last?dt:step);
            if(du>0){
                Ray r=y.beam[i];
                double f1=exp(r.l),fm=.5*(F+f1),mid=.5*(R+r.R);
                double v=r.w/r.R,z=physical(v),B1=1-D0*a2*z*z,bm=.5*(B+B1);
                double gn=(R*g+.25*du*fm*(1-3*k*bm/sq(sq(mid))))/r.R,dgn=R*dg/r.R;
                double jn=j+.5*(u+v)*(gn-g)-du*k*fm*bm*(phi+z)/(8*cube(mid)*sq(mid));
                double djn=dj+.5*(u+v)*(dgn-dg);
                // sigma_UV = -2 R_UV/R -8pi chi_U chi_V -3 k F B/R^6.
                logv+=-2*(gn-g)/mid+3*k*du*fm*bm/sq(cube(mid))
                      -4*pi*a2*(v-u)*((j-u*g)/R+(jn-v*gn)/r.R);
                dl+=-2*(dgn-dg)/mid-4*pi*a2*(v-u)*((dj-u*dg)/R+(djn-v*dgn)/r.R);
                double dq=-8*pi*mid*a2*sq(v-u)/(du*fm);
                err=max(err,abs(2*(r.R-R)/(du*fm)-q-dq/2));
                q+=dq;
                gap=min(gap,f1);
                R=r.R;F=f1;u=v;phi=z;B=B1;g=gn;dg=dgn;j=jn;dj=djn;
            }
            f.beam[i]={g,j,logv};coeff[i]=dg;integral[i]=dj;logcoef[i]=dl;
        }
        double incoming=drive(eta)/2;
        if(firstBeam!=0){
            // Additional characteristic data inside the original null edge.
            double span=mode==1?.10:.02;
            double t=clamp((eta-cut)/span,0.,1.);
            incoming=taper*(1-t*t*(3-2*t));
            if(mode==2)incoming+=.5*testDrive(eta,.98,-4);
        }
        if(!(dj>0&&isfinite(logv)&&R>0&&F>0))throw runtime_error("null chart at "+to_string(eta));
        s.in=(incoming-j)/dj;
        for(int i=firstBeam;i<=last;i++){
            f.beam[i].g+=s.in*coeff[i];
            f.beam[i].j+=s.in*integral[i];
            f.beam[i].l+=s.in*logcoef[i];
        }
        if(diag){
            double delta=(incoming-u*f.beam[firstBeam].g)/R;
            diag->b=b;diag->sigma=firstBeam?0:1/q;diag->rim=R;
            diag->mass=.5*R*(1-2*f.beam[firstBeam].g*q)+.5*k*B/cube(R);
            diag->massRate=(4*pi*a2*sq(R*delta)+W(s.v)*sq(A/s.A))*q
                           -k*D0*B*a2*phi*delta/cube(R);
            diag->gap=gap;diag->nullErr=err;
            diag->reflection=(gc+slope*s.in)*scalar(s.f)+.5*A*s.A*s.in/root-incoming;
            if(last>=firstBeam+2&&dt==0){
                auto r=y.beam[last-1],z=y.beam[last-2];
                double slopeU=(3*scalar(s.f)-4*r.w/r.R+z.w/z.R)/(2*step);
                diag->err=abs(s.out-2*Bs*slopeU/A);
            }
        }
    }
};

int main(int argc,char**argv)try{
    if(argc!=10)return 1;
    N=stoi(argv[1]);sign_bit=stod(argv[2]);amp=stod(argv[3]);dose=stod(argv[4]);duration=.08;
    double cut=stod(argv[5]),edge=stod(argv[8]);int mode=stoi(argv[6]),div=stoi(argv[7]);
    const double mask=stod(argv[9]);
    if(N%100||N<200||amp<0||dose<0||cut<.54||cut>.6||div<2||edge<.05||edge>.5||mode<0||mode>3||mask<.04||mask>.12)return 1;
    step=1./(div*N);
    const int first=-lround(1.10/step),end=lround(1.08/step),stop=lround(cut/step),m=end-first+1;
    State y(N+1,m),tmp(N+1,m);
    Stage a(N+1,m),b(N+1,m),c(N+1,m),d(N+1,m);
    Strip strip(m);
    Diamond diamond(m,mode,cut,edge);
    double x=0;
    for(int i=0;i>first;i--)x=background(x,-step);
    double A=scale(x),H=sqrt(k)*x/cube(A);
    for(int i=0;i<=N;i++)y.grid[i]={A,A,H,H,H*H,0,0,0,0,double(i)/N+first*step};
    double vcut=0,expected=k/2,channel=0;
    cout<<setprecision(16)<<"eta,t,As,hs,Gs,Vs,A0,h0,pi0,Y0,Y1,Y2,Y3,V0,V1,V2,V3,"
        "a_left,a_mid,a_right,r_mid,V_mid,plus,minus,b,sigma,rim,mass,mass_balance,gap,interface,feedback,"
        "cR,ch,cK,cf,minG,minL,minB,stop,source,axisU,phi0,psiS,edgeErr,expS,Vdot,L_mid,l_mid,in_mid,phi_mid,Z_mid,A_mid,h_mid,G_mid,T0,T1,T2,T3,tagS,Y4,T4,tag_mid\n";
    const array<double,3> start={-1.04,-1.,-.96};
    for(int i=first;i<=end;i++){
        double eta=i*step;
        if(!i){
            double shift=1-y.grid[N].v;
            for(auto& z:y.grid)z.v+=shift;
            mark(y,mask);
        }
        int startRay=(i>=stop)?diamond.edgeIndex:0;
        int last=i-first;
        {
            y.beam[last]=surface(y.grid[N]);
            y.beam[last].l=log((1-D0*sq(amp*y.grid[N].f))*sq(scale(x)));
        }
        if(i==stop)vcut=y.grid[N].v;
        auto compute=[&](State& z,Stage& F,double e,double xx,int inner,Diagnostics* diag,Monitor* mon){
            double factor=scale(xx);
            z.grid[0].out=z.grid[0].in;
            if(mode==3||inner!=0)diamond.solve(z,F,last,inner,e,e-eta,xx,diag);
            else strip.solve(z,F,last,e,factor,diag);
            if(i>=0)tagRates(z,F,factor);
            rates(z.grid,F.grid,true,factor,mon);
            for(int j=0;j<3;j++)F.path[j]=eta+step*.5>start[j]?factor/interp(z.grid,z.path[j],&Cell::L):0;
        };
        auto temp=[&](Stage& F,double h){
            for(int j=0;j<=N;j++)tmp.grid[j]=advanceCell(y.grid[j],h,F.grid[j]);
            for(int j=startRay;j<=last;j++)tmp.beam[j]={y.beam[j].R+h*F.beam[j].g,y.beam[j].w+h*F.beam[j].j,y.beam[j].l+h*F.beam[j].l};
            if(i>=0)for(int j=0;j<=N;j++)tmp.tag[j]=advanceCell(y.tag[j],h,F.tag[j]);
            for(int j=0;j<3;j++)tmp.path[j]=y.path[j]+h*F.path[j];
        };
        bool sample=i%max(1,N/800)==0||i==stop;
        Monitor mon;
        Diagnostics diag,p2,p3,p4;
        compute(y,a,eta,x,i<=stop?0:startRay,&diag,sample?&mon:nullptr);
        Cell& s=y.grid[N];
        if(sample){
            double u=clamp(y.path[1],-1.,1.),r=abs(u)*interp(y.grid,u,&Cell::A),speed=r*interp(y.grid,u,&Cell::h);
            double G=sqrt(1+sq(speed)-r*r*interp(y.grid,u,&Cell::K));
            int j=min(N-1,max(0,int(N*abs(u))));
            auto sampleV=[&](int i0){return i0==N?1/s.A:deriv<&Cell::v,1>(y.grid,i0,false)/y.grid[i0].L;};
            double Vdot=sampleV(j)+(abs(u)*N-j)*(sampleV(j+1)-sampleV(j));
            int obs[]={N/2,7*N/10,75*N/100,77*N/100};
            cout<<eta<<','<<x/(1.5*sqrt(k))<<','<<s.A<<','<<s.h<<','<<gammaR(s,1)<<','<<s.v<<','
                <<y.grid[0].A<<','<<y.grid[0].h<<','<<piF(y.grid[0]);
            for(int j:obs)cout<<','<<radius(y.grid[j],double(j)/N)*y.grid[j].f;
            for(int j:obs)cout<<','<<y.grid[j].v;
            for(double q:y.path)cout<<','<<q;
            cout<<','<<r<<','<<interp(y.grid,u,&Cell::v)<<','<<speed+G<<','<<speed-G
                <<','<<diag.b<<','<<diag.sigma<<','<<diag.rim<<','<<diag.mass<<','<<(diag.mass-expected)
                <<','<<diag.gap<<','<<diag.err<<','<<diag.reflection
                <<','<<mon.maxR<<','<<mon.maxH<<','<<mon.maxK<<','<<mon.maxF<<','<<mon.minG<<','<<mon.minL<<','<<mon.minB
                <<','<<vcut<<','<<channel<<','<<y.grid[0].v<<','<<y.grid[0].f<<','<<s.A*s.f
                <<','<<diag.nullErr<<','<<s.A*s.h-gammaR(s,1)<<','<<Vdot;
            for(auto field:{&Cell::L,&Cell::l,&Cell::in,&Cell::f,&Cell::Z,&Cell::A,&Cell::h})
                cout<<','<<interp(y.grid,u,field);
            cout<<','<<G;
            for(int idx:obs)cout<<','<<radius(y.grid[idx],double(idx)/N)*y.tag[idx].f;
            int local=4*N/10;
            cout<<','<<s.A*y.tag[N].f<<','<<.4*y.grid[local].A*y.grid[local].f<<','<<.4*y.grid[local].A*y.tag[local].f
                <<','<<r*interp(y.tag,u,&Cell::f)<<'\n';
        }
        if(i==end)break;
        if(i==stop){
            diamond.taper=a.beam[startRay].j;
            if(mode!=3)convert(y,last,startRay,scale(x));
            compute(y,a,eta,x,startRay,&diag,nullptr);
            expected=diag.mass;
        }
        double mid=background(x,step/2),next=background(x,step);
        temp(a,step/2);compute(tmp,b,eta+step/2,mid,startRay,&p2,nullptr);
        temp(b,step/2);compute(tmp,c,eta+step/2,mid,startRay,&p3,nullptr);
        temp(c,step);compute(tmp,d,eta+step,next,startRay,&p4,nullptr);
        for(auto f:{&a,&b,&c,&d}){
            double h=(f==&a||f==&d)?step/6:step/3;
            for(int j=0;j<=N;j++)y.grid[j]=advanceCell(y.grid[j],h,f->grid[j]);
            for(int j=startRay;j<=last;j++){
                y.beam[j].R+=h*f->beam[j].g;y.beam[j].w+=h*f->beam[j].j;y.beam[j].l+=h*f->beam[j].l;
            }
            if(i>=0)for(int j=0;j<=N;j++)y.tag[j]=advanceCell(y.tag[j],h,f->tag[j]);
            for(int j=0;j<3;j++)y.path[j]+=h*f->path[j];
        }
        {
            expected+=step*(diag.massRate+2*(p2.massRate+p3.massRate)+p4.massRate)/6;
            channel+=step*(diag.sigma+2*(p2.sigma+p3.sigma)+p4.sigma)/6;
        }
        x=next;
    }
}catch(const exception& e){cerr<<e.what()<<'\n';return 2;}
