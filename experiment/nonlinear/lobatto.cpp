// Two-direction Goursat solve in Y=(r,log c,phi), C++17, input via run.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
struct State {
    double r=0,h=0,p=0;
    State operator+(State y)const{return {r+y.r,h+y.h,p+y.p};}
    State operator-(State y)const{return {r-y.r,h-y.h,p-y.p};}
    double norm()const{return max({abs(r),abs(h),abs(p)});}
};
State operator*(double a,State y){return {a*y.r,a*y.h,a*y.p};}
using Row=array<State,3>;
constexpr double M[3][3]={{0,0,0},{5./24,1./3,-1./24},{1./6,2./3,1./6}};
State primitive(const Row &y,int i){
    return M[i][0]*y[0]+M[i][1]*y[1]+M[i][2]*y[2];
}
State mixed(State y,State u,State v){
    if(!(y.r>0 && abs(y.h)<12 && isfinite(y.p)))throw runtime_error("irregular cell");
    double c=exp(y.h);
    return {(.5*c*(y.r*y.r-1)-u.r*v.r)/y.r,
            (c+2*u.r*v.r)/(y.r*y.r)-u.p*v.p,
            -(u.r*v.p+v.r*u.p)/y.r};
}
double source(State y,State a){return a.h*a.r-.5*y.r*a.p*a.p;}
struct Panel {double du, start; Row U; bool on;};
using Strip=vector<Panel>;
struct Ray {string id; int n; double x,A,delta,eps,ell,b,K0,I,coef,ref; int power;};
struct Corner {State y,V,U;};
constexpr double width=1./32, amp=.25;
const double rt=sqrt(2.);
struct Data {
    bool exact;
    double a,d;
    State left(double v)const{
        if(exact)return {rt*sin(1+v/2),0,v/rt};
        double k=amp/rt;
        return {a*cos(k*v)+d*sin(k*v)/k,0,amp*v};
    }
    State tangent(double v)const{
        if(exact)return {cos(1+v/2)/rt,0,1/rt};
        double k=amp/rt;
        return {-k*a*sin(k*v)+d*cos(k*v),0,amp};
    }
};
// Analytic target traces at v=0. Propagate from z=0 (u=1).
pair<Data,Strip> target(Ray t,int N,int factor,bool exact){
    Strip cells;
    vector<pair<double,bool>> pieces;
    if(exact)pieces={{1.,false}};
    else pieces={{t.delta-t.eps,true},{t.eps,false},{t.ell,true},{1-t.delta-t.ell,false}};
    double r=t.b,s=t.b*pow(t.eps,4),z=0;
    for(auto [len,on]:pieces){
        if(len<=0)continue;
        int count=factor*max(4,int(ceil(len*N)));
        double du=len/count,w=on?sqrt(t.A):0;
        for(int i=0;i<count;i++){
            Panel c{du,1-z-(i+1)*du,{},on};
            for(int j=0;j<3;j++){
                double l=(i+1-.5*j)*du;
                c.U[j]=exact?State{-cos(1-(c.start+.5*j*du)/2)/rt,0,1/rt}:
                    State{r*w*sin(w*l)-s*cos(w*l),0,rt*w};
            }
            cells.push_back(c);
        }
        double r1=w>0?r*cos(w*len)+s*sin(w*len)/w:r+s*len;
        s=-r*w*sin(w*len)+s*cos(w*len);
        r=r1;z+=len;
    }
    reverse(cells.begin(),cells.end());
    return {Data{exact,r,t.K0/(2*r)},cells};
}
// Integrate both derivatives over each 3 x 3 Lobatto cell. Inputs are
// the lower U and left V tangents, replaced by their outgoing values.
int cell(State origin,Panel &c,Row &V,double dv){
    double du=c.du;
    array<Row,3> F{},Fnew{},iv{};
    State bottom[3],left[3];
    for(int j=0;j<3;j++){
        bottom[j]=origin+du*primitive(c.U,j);
        left[j]=dv*primitive(V,j);
    }
    for(int it=1;it<=18;it++){
        double diff=0;
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)iv[i][j]=dv*primitive(F[i],j);
        for(int j=0;j<3;j++){
            Row col={F[0][j],F[1][j],F[2][j]};
            Row inc={iv[0][j],iv[1][j],iv[2][j]};
            for(int i=0;i<3;i++){
                State Y=bottom[i]+left[j]+du*primitive(inc,i);
                Fnew[i][j]=mixed(Y,c.U[i]+iv[i][j],V[j]+du*primitive(col,i));
                diff=max(diff,(Fnew[i][j]-F[i][j]).norm());
            }
        }
        F=Fnew;
        if(diff<3e-14){
            for(int i=0;i<3;i++)c.U[i]=c.U[i]+dv*primitive(F[i],2);
            for(int j=0;j<3;j++)V[j]=V[j]+du*primitive({F[0][j],F[1][j],F[2][j]},2);
            return it;
        }
    }
    throw runtime_error("nonlinear iteration failed");
}
struct Residual {
    double cu=0,cv=0,minr=10;
    int it=0;
};
Corner advance(Strip &rows,Data data,double from,double to,int count,Residual &res){
    double dv=(to-from)/count;
    Corner out;
    for(int j=0;j<count;j++){
        double v=from+dv*j;
        State origin=data.left(v);
        Row V{data.tangent(v),data.tangent(v+dv*.5),data.tangent(v+dv)};
        for(Panel &panel:rows){
            State next=origin+panel.du*primitive(panel.U,2);
            res.minr=min(res.minr,min(origin.r,next.r));
            res.it=max(res.it,cell(origin,panel,V,dv));
            origin=next;
            double cv=V[2].r-V[0].r;
            for(int k=0;k<3;k++)cv-=dv*M[2][k]*source(origin+dv*primitive(V,k),V[k]);
            res.cv=max(res.cv,abs(cv/dv));
        }
        out={origin+dv*primitive(V,2),V[2],rows.back().U[2]};
        origin=data.left(v+dv);
        for(const auto &panel:rows){
            double cu=panel.U[2].r-panel.U[0].r;
            for(int k=0;k<3;k++)cu-=panel.du*M[2][k]*source(origin+panel.du*primitive(panel.U,k),panel.U[k]);
            res.cu=max(res.cu,abs(cu/panel.du));
            origin=origin+panel.du*primitive(panel.U,2);
        }
    }
    return out;
}
// Retain only the free data h_u, phi_u and one corner slope. Rebuild
// r_u from the incoming null constraint at the coarser resolution.
Strip constrain(const Strip &fine,double r,double slope){
    Strip coarse;
    for(size_t k=0;k<fine.size();k+=2){
        const auto &a=fine[k],&b=fine[k+1];
        Panel panel{2*a.du,a.start,{a.U[0],a.U[2],b.U[2]},a.on};
        for(auto &u:panel.U)u.r=slope;
        for(int it=0;it<12;it++){
            Row s{};
            for(int i=0;i<3;i++){
                State y{r+panel.du*primitive(panel.U,i).r,0,0};
                s[i].r=source(y,panel.U[i]);
            }
            for(int i=1;i<3;i++)panel.U[i].r=slope+panel.du*primitive(s,i).r;
        }
        slope=panel.U[2].r;
        r+=panel.du*primitive(panel.U,2).r;
        coarse.push_back(panel);
    }
    return coarse;
}
void run(Ray t,int N){
    auto [data,fine]=target(t,N,2,false);
    Residual before,after;
    advance(fine,data,0,-width,N/4,before);
    Strip rows=constrain(fine,data.left(-width).r,fine.front().U[0].r);
    Corner at=advance(rows,data,-width,0,N/8,after);
    State y=data.left(0);
    double L=0,J=0,G=0,E=0,maxh=0,split=0;
    const double cut=1-t.delta;
    for(const auto &panel:rows){
        for(int i=0;i<3;i++){
            State q=y+panel.du*primitive(panel.U,i);
            double w=panel.du*M[2][i]*exp(q.h);
            L+=w;J+=w*q.r*q.r;
            maxh=max(maxh,abs(q.h));
        }
        if(panel.start+.5*panel.du<cut)split=L;
        y=y+panel.du*primitive(panel.U,2);
    }
    J/=L;
    y=data.left(0);
    for(const auto &panel:rows){
        double ideal=panel.start+.5*panel.du<cut?0:t.A;
        for(int i=0;i<3;i++){
            State q=y+panel.du*primitive(panel.U,i);
            double a=.5*pow(L*panel.U[i].p/exp(q.h),2);
            G=max(G,2*a);
            E+=panel.du*M[2][i]*exp(q.h)/L*abs(a-ideal);
        }
        y=y+panel.du*primitive(panel.U,2);
    }
    // The target step is integrated on split panels. Changing its jump
    // to the recovered affine coordinate alters E by <= step_error.
    double jump=t.A*abs(split/L-cut);
    double K0=2*data.a*data.d/L,K1=2*y.r*at.V.r/L;
    double ru=L*at.U.r/exp(y.h),r0=L*rows.front().U[0].r;
    double Q=((1-t.x)*data.a-t.x*r0)/y.r;
    double D=1/(y.r*y.r)-t.I,ratio=D/(t.coef*pow(E,t.power));
    double cu=after.cu,cv=after.cv;
    Corner off=advance(rows,data,0,width,N/8,after);
    const auto &a=off.y;
    cout<<t.id<<','<<t.n<<','<<N<<','<<rows.size()<<','<<after.it
        <<','<<L<<','<<y.r<<','<<G<<','<<E<<','<<jump<<','<<D<<','<<ratio<<','<<t.ref
        <<','<<K0<<','<<K1<<','<<ru<<','<<Q<<','<<J<<','<<abs(J-1-K1+K0)
        <<','<<abs(y.r-t.b)<<','<<abs(G-2*t.A)<<','<<maxh
        <<','<<cu<<','<<cv<<','<<after.cu<<','<<after.cv<<','<<after.minr
        <<','<<a.r<<','<<a.p<<','<<a.h<<','<<off.U.r<<','<<2*a.r*off.V.r<<','<<off.U.p
        <<','<<data.tangent(width).r<<'\n';
}
int main(){
    cout<<setprecision(17);
    cerr<<setprecision(17)<<"N,r_error,h_error,phi_error,ru_error,rv_error,Cu,Cv\n";
    cout<<"case,n,N,cells,iterations,L,b,Gsample,E,step_error,D,ratio,reference,K0,K1,ru,Q,J,balance,b_error,G_error,max_h,Cu_first,Cv_first,Cu,Cv,min_r_nodes,off_r,off_phi,off_h,off_ru,off_Kraw,off_phiu,off_rv0\n";
    for(int N=32;N<=1024;N*=2){
        auto [data,rows]=target(Ray{},N,1,true);
        Residual res;
        Corner e=advance(rows,data,0,width,N/8,res);
        double chi=1+(width-1)/2;
        cerr<<N<<','<<abs(e.y.r-rt*sin(chi))<<','<<abs(e.y.h)<<','<<abs(e.y.p-(1+width)/rt)
            <<','<<abs(e.U.r+cos(chi)/rt)<<','<<abs(e.V.r-cos(chi)/rt)<<','<<res.cu<<','<<res.cv<<'\n';
    }
    Ray t;
    while(cin>>t.id>>t.n>>t.x>>t.A>>t.delta>>t.eps>>t.ell>>t.b>>t.K0>>t.I>>t.coef>>t.ref>>t.power)
        for(int N=32;N<=1024;N*=2)run(t,N);
}
