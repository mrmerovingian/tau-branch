// Spherical Einstein + cubic scalar + a canonical massless wave.
// Clock slices, ingoing null coordinate x. Equations in notes/raycone.md.
// C++17, no external libraries. Output to stdout and summary to stderr.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;

constexpr double ell=1./512, xi0=1.18, eta0=-.20;
double sq(double x){return x*x;}
struct Step { double s,d,dd; };
Step smooth(double x,double scale=1){
    if(x<=.001) return {0,0,0};
    if(x>=.999) return {1,0,0};
    double a=1/x,b=1/(1-x),w=exp(-abs(a-b)),v=w/(1+w);
    double y=x<.5?v:1-v,f=v*(1-v),t=(a*a+b*b)*scale;
    return {y,f*t,f*((1-2*y)*t*t+2*(b*b*b-a*a*a)*scale*scale)};
}
Step gate(double x,double a,double b,double c,double d){
    return x<c?smooth((x-a)/(b-a),1/(b-a)):smooth((x-d)/(c-d),1/(c-d));
}
struct Ref {double r,B;};
Ref add(Ref a, Ref b, double dt){return {a.r+dt*b.r,a.B+dt*b.B};}
struct Background{
    double r,B,h,hp,g,gp,gpp,n,d,dp,k1,k2,L,M,a1,a2;
    Ref vel;
    Background(double y,Ref z):r(z.r),B(z.B){
        Step c=y<0?gate(-y,.04,.06,.12,.14):gate(y,.23,.27,.52,.56);
        Step w=y<0?gate(-y,.02,.035,.15,.17):gate(y,.20,.22,.57,.59);
        double b=y<0?1.1:-3.5, C=b*c.s, cp=b*c.d*(y<0?-1:1);
        h=B-C*r;
        vel={-h,r*(1-.01*sq(r*r))-C*B};
        hp=r*r*(1-.01*sq(r*r)-cp-C*C);
        g=-2*C*r; gp=-2*r*(cp*r-C*h);
        gpp=-h*gp-2*r*r*(b*c.dd*r-2*cp*h-C*hp/r);
        n=.02*sq(r*r*r); d=n*(1+.01*w.s);
        dp=-6*h*d+.01*r*n*w.d*(y<0?-1:1);
        k1=n-gp-4*h*g+.5*g*g;
        k2=d-n+2*gp-2*h*g-2*g*g;
        L=k1+k2/4-gp;
        M=3*k2/8-gp;
        a1=-dp/2-1.5*h*(d-n)+g*(3*n+d)/4;
        a2=-.375*(dp+6*h*n-2*hp*g-2*h*gp-4*g*gp)-gpp/4+g*(L+M+1.5*g*h);
    }
};

enum {Z,J,P,T,W,R,K,IN,OUT,CHI,NC};
using State=array<double,NC>;
struct Flux {double j,p,out;};
struct Info{
    double D,nr,nt,speed,tilt,accel,minus,plus,Y,inv,matter,rho,flux;
};

template<bool monitor>
inline void local(const Background& b,double w0,const State& a, State& da, Flux& f, Info& info){
    const double r=b.r,h=b.h,hp=b.hp,g=b.g,gp=b.gp,n=b.n;
    double z=a[Z],v=1+z,t=z*(2+z),J0=a[J],p=a[P],T0=a[T],W0=a[W];
    double u=(a[IN]+a[OUT])*.5,q=(a[IN]-a[OUT])*.5;
    double j=J0/3,st=T0-j,hr=h+J0-2*T0,ht=h+T0,w=w0+W0;
    double vh=h*z+v*j,v3h=h*z*(3+z*(3+z))+j*v*v*v;
    double D=b.d+t*(1.5*(b.d-n)+gp+1.5*g*g*t)-3*g*h*z*z+2*g*v*J0;
    double num=t*(b.a1+t*(b.a2+t*g*b.M))+vh*(-3*n+1.5*t*(g*g*(2+t)-b.k2)-6*g*vh)
              +g*((1+t)*(u*u+6*st*st)-2*p*p);
    double A=num/D,alpha=-p/v,fac=1/(r*v),vv=g*(1+t);
    double dr=t*(b.L+b.M*t)+1.5*g*v3h+u*u-1.5*vv*A;
    double rho=t*(.5*b.k1+b.k2*(.5+.375*t)-.5*(1+t)*gp)+3*g*v3h+.5*(u*u+q*q);
    double pr=.5*t*(b.k1+.25*t*b.k2-(1+t)*gp)-vv*A+.5*(u*u+q*q);
    double ne=u*q-vv*p;
    double w2=W0*(2*w0+W0),inv=(r*r+w0*w0)*expm1(-2*a[R]);
    da[Z]=(A-p)*fac;
    da[J]=(-2*h*J0-sq(J0-2*T0)-2*T0*T0-dr+alpha*(alpha+2*w)-3*z*hp)*fac;
    da[P]=(alpha*A-hr*p)*fac;
    da[T]=(.5*(w2-inv-3*(2*h+T0)*T0-pr+ne)+(alpha-J0+3*T0)*w-z*hp)*fac;
    da[W]=(-T0*w-h*W0+alpha*ht-.5*(ne+inv-3*w2+2*ht*J0-3*T0*T0-rho)
           -z*(r*r+w0*w0-h*w0))*fac;
    da[R]=(T0-W0-z*(h-w0))*fac;
    da[K]=(alpha-J0+2*T0+z*h)*fac;
    da[IN]=((2*w+alpha)*q-(3*h+J0)*u+alpha*u-hr*q)*fac;
    da[OUT]=((2*w+alpha)*q-(3*h+J0)*u-alpha*u+hr*q)*fac;
    da[CHI]=a[OUT]*fac;
    f={J0-alpha,p-A,2*a[OUT]};
    if(monitor){
        double N=n+.5*t*(b.k2-g*g*(2+t))+4*g*vh+2*g*A;
        double shift=2*g*p/D, nr=(N+4*g*v*st)/D+sq(shift), nt=(N-2*g*v*st)/D;
        double Y=D+6*g*v*st;
        info={D,nr,nt,sqrt(max(0.,nr))+abs(shift),shift,A,ht-w,ht+w,Y,
              D*D*nr-Y*Y/3,u,rho,ne};
    }
}

struct Mesh {
    int M,rad,N;
    double dx,dt,amp,ds,cs;
    vector<State> x,tmp,rate,sum;
    vector<Info> info;
    vector<Flux> flux;
    Ref ref;
    double worst=0,minD=1,minr=1,mint=1,mspeed=1,bound=1,maxerr=0,first=9,marg=1;
    Mesh(int m,int width,double a,int refine):M(m),rad(m/8),N(rad+m+m*width/8+1),
         dx(ell/m),dt(1./(2200*m*refine)),amp(a),ds(sin(dx)),cs(cos(dx)),x(N),tmp(N),rate(N),sum(N),info(N),flux(N+4) {
        ref={1,0};
        for(int i=0;i<4000;++i){
            double d=-.2/4000,y=d*i;
            auto b=Background(y,ref).vel,c=Background(y+d/2,add(ref,b,d/2)).vel;
            auto e=Background(y+d/2,add(ref,c,d/2)).vel,f=Background(y+d,add(ref,e,d)).vel;
            for(auto k:{b,c,c,e,e,f})ref=add(ref,k,d/6);
        }
        Background b(eta0,ref);
        for(int i=0;i<N;++i){
            double y=pos(i),xi=xi0+y*ell;
            auto h=gate(-y,0,.25,.75,1),l=gate(y-1,0,.25,.75,1);
            double factor=sq(sin(xi0)/sin(xi)),u=a*factor*(h.s-l.s);
            double ux=a*factor*(-h.d-l.d)/ell-2*u/tan(xi);
            x[i][Z]=-(u*u/b.n)/(1+sqrt(1-u*u/b.n));
            x[i][P]=-b.r*u*ux/(b.n*(1+x[i][Z]));
            x[i][IN]=x[i][OUT]=u;
        }
    }
    double pos(int i)const{return (i-rad)*1./M-1;}
    double theta(double y,int i)const{return xi0+pos(i)*ell-(y-eta0);}
    // Seventh order left-biased upwind derivative, with lower-order exit formulas.
    template<double Flux::*k>
    inline double diff(const Flux* a,int after)const{
        auto q=[&](int j){return a[j].*k;};
        if(after>=3)return (3*q(-4)-28*q(-3)+126*q(-2)-420*q(-1)+105*q(0)
                              +252*q(1)-42*q(2)+4*q(3))/420;
        if(after==2)return (-2*q(-3)+15*q(-2)-60*q(-1)+20*q(0)+30*q(1)-3*q(2))/60;
        if(after==1)return (q(-2)-6*q(-1)+3*q(0)+2*q(1))/6;
        return (q(-2)-4*q(-1)+3*q(0))/2;
    }
    template<bool monitor>
    inline void rhs(double y,const Background& b,const vector<State>& a){
        double ang=theta(y,0),s=sin(ang),c=cos(ang);
        for(int i=0;i<N;i++){
            local<monitor>(b,b.r*c/s,a[i],rate[i],flux[i+4],info[i]);
            double t=c*cs-s*ds; s=s*cs+c*ds; c=t;
        }
        for(int i=0;i<N;i++){
            double w=exp(a[i][K])/((1+a[i][Z])*dx);
            const Flux* f=&flux[i+4];
            int j=N-i-1;
            rate[i][J]-=w*diff<&Flux::j>(f,j);
            rate[i][P]-=w*diff<&Flux::p>(f,j);
            rate[i][OUT]-=w*diff<&Flux::out>(f,j);
        }
    }
    void stage(double y,int k,Ref& half,Ref& total){
        Background b(y+(k==3?dt:k?dt/2:0),half);
        rhs<false>(y+(k==3?dt:k?dt/2:0),b,k==0?x:tmp);
        double w=dt*((k==1||k==2)?1./3:1./6),d=k==2?dt:dt/2;
        total=add(total,b.vel,w);
        half=add(ref,b.vel,d);
        for(int i=0;i<N;++i)
            for(int j=0;j<NC;++j){
                if(!k)sum[i][j]=0;
                sum[i][j]+=w*rate[i][j];
                if(k==3)x[i][j]+=sum[i][j];
                else tmp[i][j]=x[i][j]+d*rate[i][j];
            }
    }
    double derivative(int i,int k)const{
        auto q=[&](int j){return x[i+j][k];};
        return (45*(q(1)-q(-1))-9*(q(2)-q(-2))+q(3)-q(-3))/(60*dx);
    }
    bool observe(double y,bool emit){
        Background b(y,ref);
        rhs<true>(y,b,x);
        double lmin=1e9,rmin=1e9,peak=0,perr=0,pmax=0;
        double back=0,re=0,te=0,we=0,qe=0,edge=0;
        for(int i=0;i<N;++i){
            auto q=info[i];
            if(!isfinite(q.D+q.nr+q.nt)||q.D<=0||q.nr<=0||q.nt<=0){
                fprintf(stderr,"loss %.9g %.5g D %.6g nr %.6g nt %.6g\n",y,pos(i),q.D,q.nr,q.nt);return false;
            }
            double left=sqrt(q.nr)-q.tilt;
            if(i>=N-4)edge=max(edge,left);
            back=max(back,left);
            if(i<rad||i>rad+M)continue;
            minD=min(minD,q.D);minr=min(minr,q.nr);mint=min(mint,q.nt);
            mspeed=max(mspeed,q.speed);marg=min(marg,q.inv/(q.D*q.D));
            if(q.speed>1.0000001)first=min(first,y);
            lmin=min(lmin,q.nt);rmin=min(rmin,q.nr);peak=max(peak,q.speed);
            double p_err=abs(b.r*exp(x[i][K])*derivative(i,Z)-x[i][P]);
            perr=max(perr,p_err);pmax=max(pmax,abs(x[i][P]));
            if(emit){
                const auto& a=x[i];
                double w0=b.r/tan(theta(y,i)),w=w0+a[W],l=b.r*exp(a[K]),k=expm1(a[K]);
                double inv0=sq(b.r)+sq(w0),inv=inv0*expm1(-2*a[R]);
                re=max(re,abs(l*derivative(i,R)+k*w0-a[W]));
                te=max(te,abs(l*derivative(i,T)-(a[J]-3*a[T])*w+.5*q.flux));
                we=max(we,abs(l*derivative(i,W)-k*inv0-.5*(inv-3*a[W]*(w+w0)
                        +2*(b.h+a[T])*a[J]-3*sq(a[T])-q.rho)));
                qe=max(qe,abs(l*derivative(i,CHI)-.5*(a[IN]-a[OUT])));
            }
        }
        worst=max(worst,perr);bound=max(bound,edge);
        if(emit){
            int i=rad+M/2,refi=rad+29*M/32;
            auto q=info[i];const auto& a=x[i];
            printf("%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
                   y,a[CHI]/amp,q.matter/amp,a[Z],a[J],a[P],a[T],a[K],q.minus,q.plus,q.D,q.nr,q.nt,q.speed,lmin,rmin,peak,pmax,perr,
                   x[refi][CHI]/amp,info[refi].speed,back,edge,re,te,we,qe);
        }
        return true;
    }
    bool run(double end){
        int count=lround((end-eta0)/dt);
        for(int j=0;j<=count;j++){
            double y=eta0+j*dt;
            if((j%(M/4)==0||j==count)&&!observe(y,j%M==0||j==count))return false;
            if(j==count)break;
            Ref half=ref,total=ref;
            for(int k=0;k<4;k++)stage(y,k,half,total);
            ref=total;
        }
        return true;
    }
};

int main(int argc,char** argv){
    if(argc<3)return 1;
    int m=atoi(argv[1]),width=argc>4?atoi(argv[4]):3;
    double amp=atof(argv[2]);
    if(m<32||m%32||width<1||width>7||(argc>5&&atoi(argv[5])<1)||!(abs(amp)>0&&abs(amp)<.01))return 1;
    Mesh a(m,width,amp,argc>5?atoi(argv[5]):1);
    puts("eta,chi,u,z,J,p,T,loglambda,minus,plus,D,cr2,ct2,speed,minT,minR,fast,maxP,perr,chi29,speed29,back,edge,re,te,we,qe");
    bool ok=a.run(argc>3?atof(argv[3]):.60);
    fprintf(stderr,"amp %.6g M %d minD %.6g minR %.9g minT %.9g speed %.10g edge %.10g first %.8g inv %.6g err %.4g\n",
        a.amp,a.M,a.minD,a.minr,a.mint,a.mspeed,a.bound,a.first,a.marg,a.worst);
    return ok?0:2;
}
