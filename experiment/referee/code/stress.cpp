#define main unused_solver_main
#include "evolve.cpp"
#undef main
struct Profile {
    int kind,start8,probe8,adjust=0;
    double a,p,d,V,A,mu,w,B,phase,phase2,rate,shift,nu,s,slack;
    double flux(double u) const {
        double z=(u-mu)/w, q=exp(-.5*z*z), j=(u-mu-shift)/(1.25*w);
        switch(kind){
        case 0:return A*.5*(1+tanh(z));
        case 1:return A*(q-.83*exp(-.5*j*j));
        case 2:return A*q*cos(rate*z+phase);
        case 3:return A*q;
        case 4:return .5*A*(1+tanh(z))*(.74+.26*sin(rate*(2-u)+phase));
        default:return A*exp(-.5*sq((2-u)/w));
        }
    }
    double other(double v) const {return B*cos(nu*v/V+phase2);}
};
struct Meas{double s0=0,a0=0;};
thread_local Meas obs;
#include "instrumented.hpp"
Profile initial(int i){
    Draw rng{UINT64_C(0x8417cb3a671c29af)^((i+1)*UINT64_C(0x632be59bd9b4e019))};
    int starts[]={2,4,6,8,10,12,14,15};
    Profile d{};
    d.kind=i%6;d.start8=starts[int(rng(0,8))];d.probe8=1+int(rng(0,7));
    double start=d.start8/8.,L=2-start;
    d.w=L*exp(rng(log(.018),log(.21)));
    d.mu=2-L*rng(.07,.92);d.shift=d.w*rng(.9,3.5);
    d.A=rng(.38,2.9)/sqrt(L);
    if(d.kind==3 || d.kind==5){
        d.w=exp(rng(log(.0012),log(.038)));
        d.A=rng(.35,1.5)/sqrt(d.w);
    }
    if(d.kind==0||d.kind==4)d.w=L*exp(rng(log(.004),log(.09)));
    d.phase=rng(0,6.283185307179586);d.phase2=rng(0,6.283185307179586);
    d.rate=d.kind==4?rng(7,120):rng(.5,5.);
    d.nu=rng(1.,17.);d.B=rng(.02,3.);
    d.s=exp(rng(log(.00015),log(.35)));
    d.slack=exp(rng(log(.0004),log(.33)));
    // Backward integration on v=0. No cap formula.
    constexpr int n=2048;
    const double h=1./n;
    for(;;){
        State y{1,-d.s,0};double J=0,T=0,low=1;
        for(int k=2*n;k>0;--k){
            State z=side(y,-h,d.flux(k*h),d.flux((k-.5)*h),d.flux((k-1)*h));
            double inc=.5*h*(sq(z.r)+sq(y.r));
            T+=inc;if(k>n*d.start8/8)J+=inc;
            low=min(low,z.r);y=z;
        }
        if(low>.03){
            double scale=sqrt((1-d.slack)*L/J);
            d.a=scale*y.r;d.p=scale*y.h;
            d.d=(rng(.1,.9)*d.slack*L+start-scale*scale*(T-J))/(2*d.a);
            d.V=exp(rng(log(.0003),log(.053)))*min(1.,sq(d.a));
            return d;
        }
        if(++d.adjust>20)throw runtime_error("bad data");
        d.A*=.72;
    }
}
struct Sample {Profile d;Result r[4];Meas m[4];};
int main(int argc,char**argv){
    if(argc!=4)return 2;
    int first=stoi(argv[1]),count=stoi(argv[2]),base=stoi(argv[3]);
    vector<Sample> out(count);vector<thread> workers;atomic<int> pos{0};
    for(int worker=0;worker<10;worker++)workers.emplace_back([&]{
        for(;;){
            int i=pos.fetch_add(1);if(i>=count)return;
            auto &s=out[i];s.d=initial(i+first);
            for(int j=0;j<4;j++){
                int n=base<<j;obs={};
                s.r[j]=evolution(s.d,i+first,n,n*s.d.start8/8);
                s.m[j]=obs;
            }
        }
    });
    for(auto &t:workers)t.join();
    cout<<"id,kind,start8,probe8,adjust,N,ok,b,x,G,J,K0,K1,ru,cu,cv,balance,Ggeom,minr,s0,a0,width,A,rate,slack,V\n"<<setprecision(15);
    for(auto &s:out)for(int j=0;j<4;j++){
        auto &o=s.r[j];auto &d=s.d;
        cout<<o.id<<','<<d.kind<<','<<d.start8<<','<<d.probe8<<','<<d.adjust<<','<<(base<<j)<<','<<o.ok<<','<<o.b<<','<<o.x<<','<<o.G<<','<<o.J<<','<<o.K0<<','<<o.K1<<','<<o.ru<<','<<o.cu<<','<<o.cv<<','<<o.balance<<','<<o.geom<<','<<o.minimum<<','<<s.m[j].s0<<','<<s.m[j].a0<<','<<d.w<<','<<d.A<<','<<d.rate<<','<<d.slack<<','<<d.V<<'\n';
    }
}
