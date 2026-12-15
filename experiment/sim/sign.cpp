// Post-hoc direction control. Instrumented header created by sign.py in scratch.
#define main original_main
#include "evolve.cpp"
#undef main
struct Diagnostic { double start_r=0, start_slope=0; };
thread_local Diagnostic measured;
#include "measured.hpp"
struct Item { Data input; Result result; Diagnostic point; };
int main(int argc,char** argv){
    if(argc!=4)return 2;
    int n=stoi(argv[1]); bool reverse=stoi(argv[2])==1;
    if(n<16||n%16)return 2;
    ifstream ids(argv[3]);
    vector<int> keys;
    int key;
    while(ids>>key)keys.push_back(key);
    if(keys.empty())return 2;
    vector<Item> out(keys.size());vector<thread> workers;atomic<int> pos{0};
    for(int worker=0;worker<10;worker++)workers.emplace_back([&]{
        for(;;){
            int i=pos.fetch_add(1);if(i>=int(keys.size()))return;
            int id=keys[i];
            Data d=make_data(reverse?20261216:20261215,id);
            if(reverse){
                Draw rng{UINT64_C(0xdfa76abc53b81293)*uint64_t(id+1)};
                d.a=rng(.53,.999); d.p=-d.a*rng(.002,.18);
                double r1=d.a+d.p;
                double missing=1-(sq(d.a)+d.a*r1+sq(r1))/3;
                d.d=(missing+rng(.003,.95)*(1-sq(r1)))/(2*d.a);
                d.A*=rng(.08,.8);
            }
            measured=Diagnostic{};
            Result result=increments(d,id,n);
            out[i]={d,result,measured};
        }
    });
    for(auto &t:workers)t.join();
    cout<<"id,ok,b,x,G,J,K0,K1,ru,cu,cv,balance,Ggeom,minr,r_initial,p_initial,d_initial,r0,s0\n"<<setprecision(15);
    for(auto &i:out){
        auto &o=i.result;auto &d=i.input;
        cout<<o.id<<','<<o.ok<<','<<o.b<<','<<o.x<<','<<o.G<<','<<o.J<<','<<o.K0<<','<<o.K1<<','<<o.ru<<','<<o.cu<<','<<o.cv<<','<<o.balance<<','<<o.geom<<','<<o.minimum<<','<<d.a<<','<<d.p<<','<<d.d<<','<<i.point.start_r<<','<<i.point.start_slope<<'\n';
    }
}
