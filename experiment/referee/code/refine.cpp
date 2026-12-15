// Original reference run 81837, then all flagged cases on non-nested and fine grids.
#define main original_main
#include "evolve.cpp"
#undef main
#include "differences.hpp"
#include "profile.hpp"
#include <sstream>
int main(){
    vector<int> ids{-1};int key;
    while(cin>>key)ids.push_back(key);
    vector<string> output(ids.size());vector<thread> workers;atomic<int> pos{0};
    for(int worker=0;worker<10;worker++) workers.emplace_back([&]{
        for(;;){
            int i=pos.fetch_add(1);if(i>=int(ids.size()))return;
            int id=ids[i];ostringstream result;result<<setprecision(16);
            Profile d=initial(max(0,id));
            for(int n:{128,256,512,1024,1536,2048,3072,4096,6176}){
                obs={};
                Result r=id==-1?increments(make_data(20261215,81837),81837,n):evolution(d,id,n,n*d.start8/8);
                result<<id<<','<<n<<','<<r.ok<<','<<r.b<<','<<r.x<<','<<r.G<<','<<r.J<<','<<r.K0<<','<<r.K1<<','<<r.ru<<','<<r.cu<<','<<r.cv<<','<<r.balance<<','<<r.geom<<','<<r.minimum<<','<<obs.s0<<'\n';
            }
            output[i]=result.str();
        }
    });
    for(auto &t:workers)t.join();
    cout<<"id,N,ok,b,x,G,J,K0,K1,ru,cu,cv,balance,Ggeom,minr,s0\n";
    for(const auto& row:output)cout<<row;
}
