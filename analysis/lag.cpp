// C++17. Exact OU innovations on irregular times. Run from the repository root.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
struct Datum { double t,m,s,chi,air,zprms; int r; };
using Season=vector<Datum>;
struct Model { string id; double scale=.04, tau=40, floor=.015, ratio=1; };
using Four=array<double,4>;
constexpr int steps=161;
constexpr double lag(int i){return .5*i-40;}
vector<Season> read(){
    ifstream file("data/dense-observed.csv");string line;
    if(!getline(file,line) || line.substr(0,15)!="mjd,band,mag,ma") throw runtime_error("Missing ZTF input");
    vector<Datum> points;
    while(getline(file,line)){
        string item;stringstream st(line);vector<string> f;
        while(getline(st,item,','))f.push_back(item);
        if(f.size()!=19 || stoi(f[4])!=0) throw runtime_error("ZTF columns");
        points.push_back({stod(f[6])-2400000.5,stod(f[2])-13,stod(f[3]),stod(f[9]),
                          stod(f[11]),stod(f[13]),int(f[1]=="r")});
    }
    sort(points.begin(),points.end(),[](const Datum&a,const Datum&b){return a.t<b.t;});
    vector<Season> seasons;
    for(auto &p:points){
        if(seasons.empty() || p.t-seasons.back().back().t>100)seasons.emplace_back();
        seasons.back().push_back(p);
    }
    if(points.size()!=1190 || seasons.size()!=8)throw runtime_error("Unexpected sampling");
    return seasons;
}
struct Item {
    double t,decay,gain,inv,amplitude,innovation,noise;
    int index;
    Four X;
};
struct Result { double score,chi2; };
struct Fit {
    vector<Item> data;
    double penalty=0;
    double L[4][4]{};
    Fit(const Season &v,const Model &m,double delay,bool independent=false){
        for(int j=0;j<(int)v.size();j++){
            auto p=v[j];
            Item row{};row.index=j;
            row.t=p.t-delay*p.r;
            row.amplitude=p.r?m.ratio:1;
            row.noise=hypot(p.s,m.floor);
            row.X[2*p.r]=1;
            row.X[2*p.r+1]=(p.t-v[0].t)/100;
            data.push_back(row);
        }
        stable_sort(data.begin(),data.end(),[&](const Item&a,const Item&b){
            if(independent && v[a.index].r!=v[b.index].r)return v[a.index].r<v[b.index].r;
            return a.t<b.t;
        });
        Four state{};double last=0,P=0;int prev=-1;
        for(auto &row:data){
            int band=v[row.index].r;
            bool restart=prev<0 || (independent&&prev!=band);
            row.decay=restart?0:exp(-(row.t-last)/m.tau);
            row.innovation=m.scale*sqrt(max(0.,1-row.decay*row.decay));
            P=P*row.decay*row.decay+row.innovation*row.innovation;
            double s=P*row.amplitude*row.amplitude+row.noise*row.noise;
            row.inv=1/sqrt(s);penalty+=log(s);
            row.gain=P*row.amplitude/s;
            P*=row.noise*row.noise/s;
            for(int i=0;i<4;i++){
                double pred=row.decay*state[i],d=row.X[i]-row.amplitude*pred;
                state[i]=pred+row.gain*d;
                row.X[i]=row.inv*d;
                for(int k=0;k<=i;k++)L[i][k]+=row.X[i]*row.X[k];
            }
            prev=band;last=row.t;
        }
        for(int i=0;i<4;i++)for(int j=0;j<=i;j++){
            double q=L[i][j];
            for(int k=0;k<j;k++)q-=L[i][k]*L[j][k];
            if(i==j){
                if(!(q>1e-14))throw runtime_error("Singular design");
                penalty+=log(q);L[i][i]=sqrt(q);
            }else L[i][j]=q/L[j][j];
        }
    }
    Result score(const vector<double>&y) const{
        Four z{};double state=0,q=0;
        for(const auto &row:data){
            double pred=state*row.decay,d=y[row.index]-row.amplitude*pred;
            state=pred+row.gain*d;
            d*=row.inv;q+=d*d;
            for(int i=0;i<4;i++)z[i]+=row.X[i]*d;
        }
        for(int i=0;i<4;i++){
            for(int j=0;j<i;j++)z[i]-=L[i][j]*z[j];
            z[i]/=L[i][i];q-=z[i]*z[i];
        }
        return {-.5*(penalty+q),q};
    }
    vector<double> sample(mt19937_64 &rng) const{
        // Fixed transform and engine. No library-dependent normal_distribution.
        auto normal=[&](){
            auto uniform=[&](){return (double(rng()>>12)+.5)/4503599627370496.;};
            double r=sqrt(-2*log(uniform()));
            return r*cos(6.283185307179586*uniform());
        };
        vector<double> y(data.size());double state=0;
        for(const auto &row:data){
            state=state*row.decay+row.innovation*normal();
            y[row.index]=state*row.amplitude+row.noise*normal();
        }
        return y;
    }
};
int main(){
    auto seasons=read();
    vector<Model> models={{"base"},{"slow",.04,120},{"fast",.04,10},{"quiet",.02},
        {"strong",.08},{"nominal",.04,40,0},{"noisy",.04,40,.03},
        {"red_low",.04,40,.015,.75},{"red_high",.04,40,.015,1.25},{"quality"},{"night"}};
    // Retrospective split. No cross-band correlation or lag enters this selection.
    ofstream selection("data/lag-training.csv");
    selection<<setprecision(15)<<"scale,tau,floor,ratio,training_score\n";
    double bestTrain=-1e200;
    Model fitted{"fitted"};
    for(double scale:{.01,.02,.04,.08,.16})
    for(double tau:{5.,10.,20.,40.,80.,160.,320.})
    for(double floor:{0.,.005,.01,.015,.02,.03})
    for(double ratio:{.5,.75,1.,1.25,1.5}){
        Model candidate{"fitted",scale,tau,floor,ratio};
        double total=0;
        for(int j=0;j<4;j++){
            vector<double> y;for(auto p:seasons[j])y.push_back(p.m);
            total+=Fit(seasons[j],candidate,0,true).score(y).score;
        }
        selection<<scale<<','<<tau<<','<<floor<<','<<ratio<<','<<total<<'\n';
        if(total>bestTrain){bestTrain=total;fitted=candidate;}
    }
    models.push_back(fitted);
    cout<<"fitted: "<<fitted.scale<<" "<<fitted.tau<<" "<<fitted.floor<<" "<<fitted.ratio<<'\n';
    ofstream out("data/lag.csv"),power("data/lag-injections.csv");
    out<<setprecision(15)<<"model,season,n,lag,score,chi2,independent,delta\n";
    power<<setprecision(15)<<"input,trial,best,delta,above_zero,chi2\n";
    for(const Model &m:models){
        array<double,steps> total{},resid{};
        int id=0,N=0;double indTotal=0;
        for(auto v:seasons){
            ++id;
            if(m.id=="quality")v.erase(remove_if(v.begin(),v.end(),[](auto p){
                return p.chi>2 || p.air>2 || p.zprms>.05;
            }),v.end());
            if(m.id=="night"){
                Season reduced;
                for(auto p:v){
                    if(none_of(reduced.begin(),reduced.end(),[&](auto q){
                        return q.r==p.r && floor(q.t)==floor(p.t);
                    }))reduced.push_back(p);
                }
                v=reduced;
            }
            vector<double> y;
            for(auto p:v)y.push_back(p.m);
            double single=Fit(v,m,0,true).score(y).score;
            N+=v.size();indTotal+=single;
            for(int i=0;i<steps;i++){
                auto r=Fit(v,m,lag(i)).score(y);
                total[i]+=r.score;resid[i]+=r.chi2;
                out<<m.id<<','<<id<<','<<v.size()<<','<<lag(i)<<','<<r.score<<','<<r.chi2<<','<<single<<','<<r.score-single<<'\n';
            }
        }
        for(int i=0;i<steps;i++)out<<m.id<<",0,"<<N<<','<<lag(i)<<','<<total[i]<<','<<resid[i]<<','<<indTotal<<','<<total[i]-indTotal<<'\n';
        int best=int(max_element(total.begin(),total.end())-total.begin());
        cout<<m.id<<" best "<<lag(best)<<" delta "<<total[best]-indTotal<<" zero gap "<<total[best]-total[80]<<" chi2 "<<resid[best]<<" dof "<<N-32<<'\n';
    }
    mt19937_64 rng(2732026);
    vector<vector<Fit>> fits;
    for(const auto &v:seasons){
        fits.emplace_back();
        for(int i=0;i<steps;i++)fits.back().emplace_back(v,models[0],lag(i));
        fits.back().emplace_back(v,models[0],0,true);
    }
    for(double truth:{-999.,0.,10.422,13.896,27.792}){
        vector<Fit> generators;
        for(const auto &v:seasons)generators.emplace_back(v,models[0],truth<0?0:truth,truth<0);
        for(int rep=1;rep<=256;rep++){
            array<double,steps+1> scores{},q{};
            for(int j=0;j<(int)seasons.size();j++){
                auto y=generators[j].sample(rng);
                for(int i=0;i<=steps;i++){
                    auto r=fits[j][i].score(y);
                    scores[i]+=r.score;q[i]+=r.chi2;
                }
            }
            int best=int(max_element(scores.begin(),scores.begin()+steps)-scores.begin());
            if(truth<0)power<<"independent";else power<<truth;
            power<<','<<rep<<','<<lag(best)<<','<<scores[best]-scores[steps]<<','<<scores[best]-scores[80]<<','<<q[best]<<'\n';
        }
    }
}
