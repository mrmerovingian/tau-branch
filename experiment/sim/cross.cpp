// Same family, same initial data. Post-screen diagnostics on a finer grid.
#define main original_main
#include "evolve.cpp"
#undef main
#include "differences.hpp"
int main(int argc,char** argv){
    if(argc!=4)return 2;
    int n=stoi(argv[1]),frac=stoi(argv[2]),count=stoi(argv[3]);
    if(n<16||n%16||frac<1||frac>3||count<1)return 2;
    vector<Result> out(count);vector<thread> workers;atomic<int> pos{0};
    for(int worker=0;worker<10;worker++)workers.emplace_back([&]{
        for(;;){
            int i=pos.fetch_add(1);if(i>=count)return;
            out[i]=increments(make_data(20261215,i),i,n,n*frac/2);
        }
    });
    for(auto &t:workers)t.join();
    cout<<"id,ok,b,x,G,J,K0,K1,ru,cu,cv,balance,Ggeom,minr\n"<<setprecision(13);
    for(auto &o:out)cout<<o.id<<','<<o.ok<<','<<o.b<<','<<o.x<<','<<o.G<<','<<o.J<<','<<o.K0<<','<<o.K1<<','<<o.ru<<','<<o.cu<<','<<o.cv<<','<<o.balance<<','<<o.geom<<','<<o.minimum<<'\n';
}
