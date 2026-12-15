// Designed profiles, separate from the main sweep. Same local evolution and stop rules.
#define main original_main
#include "evolve.cpp"
#undef main
#include <sstream>
#ifdef INCREMENTS
#include "differences.hpp"
#endif
struct Shot {double a,p,J,T;};
// Set f(2)=1, f_u(2)=-s and integrate the initial characteristic backwards.
Shot shoot(Data d,double s,int n){
    auto f=State{1,-s,0};
    double step=1./n,whole=0,last=0;
    for(int i=2*n;i>0;--i){
        auto g=side(f,-step,d.flux(i*step),d.flux((i-.5)*step),d.flux((i-1)*step));
        double j=.5*step*(sq(f.r)+sq(g.r));
        if(i>n)last+=j;
        whole+=j;f=g;
    }
    return {f.r,f.h,last,whole};
}
string control(int k,double G,double eta){
    Data d{0,0,0,0,0,sqrt(G),1.,.014/sqrt(G),.8,.42,0};
    double s=.05*eta,lo=2-min(1.,2.65/G),hi=2;
    for(int j=0;j<48;j++){
        d.mu=(lo+hi)/2;
        if(shoot(d,s,4096).a>eta)hi=d.mu;else lo=d.mu;
    }
    Shot y=shoot(d,s,65536);
    if(abs(y.a-eta)>1e-7)throw runtime_error("shooting bracket");
    double b=sqrt((1-.4*eta)/y.J);
    d.a=y.a*b;d.p=y.p*b;d.V=.04*sq(d.a);
    d.d=(.2*eta+1-sq(b)*(y.T-y.J))/(2*d.a);
    ostringstream out;out<<setprecision(15);
    for(int n:{512,1024,2048,4096}){
#ifdef INCREMENTS
        Result r=increments(d,0,n);
#else
        Result r=run(d,0,n);
#endif
        out<<k<<','<<G<<','<<eta<<','<<d.mu<<','<<d.a<<','<<d.p<<','<<d.d<<','<<d.V<<','<<n<<','<<r.ok<<','<<r.b<<','<<r.x<<','<<r.G<<','<<r.J<<','<<r.K0<<','<<r.K1<<','<<r.ru<<','<<r.cu<<','<<r.cv<<','<<r.balance<<','<<r.geom<<'\n';
    }
    return out.str();
}
int main(){
    double caps[]={2,3,5,10,20,35};
    double intercepts[]={.15,.08,.04,.02,.012};
    vector<string> out(30);vector<thread> workers;atomic<int> pos{0};
    for(int worker=0;worker<10;worker++)workers.emplace_back([&]{
        for(;;){
            int i=pos.fetch_add(1);if(i>=30)return;
            out[i]=control(i,caps[i/5],intercepts[i%5]);
        }
    });
    for(auto &t:workers)t.join();
    cout<<"id,G0,eta,onset,a,p,d,V,N,ok,b,x,G,J,K0,K1,ru,cu,cv,balance,Ggeom\n";
    for(auto &s:out)cout<<s;
}
