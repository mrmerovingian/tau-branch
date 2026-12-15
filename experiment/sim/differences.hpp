// Companion implementation for thin rectangles. Propagate v-increments directly.
// This avoids subtracting nearly equal radii twice in the transverse constraint.
Result increments(Data d,int id,int n, int start=0) {
    if(!start)start=n;
    Result o{id};
    const int nu=2*n,nv=n/4,probe=3*nv/4;
    double du=1./n,dv=d.V/nv;
    vector<State> old(nu+1),now(nu+1),vs(nu+1),ray(nu+1);
    State y{d.a,d.p,0},edge{d.a,d.d,0};
    old[0]={d.a,0,0};o.minimum=d.a;
    for(int i=1;i<=nu;i++){
        y=side(y,du,d.flux((i-1)*du),d.flux((i-.5)*du),d.flux(i*du));
        if(!(y.r>.01))return o;
        old[i]={y.r,0,y.f};o.minimum=min(o.minimum,y.r);
    }
    double su=0,sv=0;
    for(int j=1;j<=nv;j++){
        // Same RK4, storing the increment before addition to the value.
        auto eval=[&](State q,double v)->State{
            double g=d.other(v);return {q.h,-.5*q.r*g*g,g};
        };
        auto a=eval(edge,(j-1)*dv);
        auto b=eval(edge+(.5*dv)*a,(j-.5)*dv);
        auto c=eval(edge+(.5*dv)*b,(j-.5)*dv);
        auto e=eval(edge+dv*c,j*dv);
        State step=(dv/6)*(a+2*b+2*c+e);
        edge=edge+step;now[0]={edge.r,0,edge.f};
        if(!(edge.r>.01))return o;
        State V{step.r,0,step.f};
        for(int i=1;i<=nu;i++){
            State U=old[i]-old[i-1],mid=old[i-1]+.5*(U+V);
            State corr=mixed(mid,U,V,du*dv);
            for(int iter=0;iter<2;iter++)
                corr=mixed(mid+.25*corr,U+.5*corr,V+.5*corr,du*dv);
            V=V+corr;
            now[i]=old[i]+V;
            if(!(now[i].r>.01&&abs(now[i].h)<8&&isfinite(now[i].f)))return o;
            o.minimum=min(o.minimum,now[i].r);
            if(i>=2)su+=sq(constraint(now[i-2],now[i-1],now[i],du));
            if(j>=2){
                State g=(.5/dv)*(vs[i]+V);
                double rr=(V.r-vs[i].r)/sq(dv), hr=g.h*g.r, ff=.5*old[i].r*sq(g.f);
                sv+=sq((rr-hr+ff)/(1+abs(rr)+abs(hr)+ff));
                if(j==probe+1){
                    double k=2*old[i].r*g.r;
                    if(i==start)o.K0=k;
                    if(i==nu)o.K1=k;
                }
            }
            vs[i]=V;
        }
        if(j==probe)ray=now;
        old.swap(now);
    }
    o.cu=sqrt(su/((nu-1)*nv));o.cv=sqrt(sv/((nv-1)*nu));
    double L=0,P=0;
    for(int i=1;i<=nu;i++)(i<=start?P:L)+=.5*du*(exp(ray[i-1].h)+exp(ray[i].h));
    o.x=P/(P+L);o.b=ray[nu].r;o.K0/=L;o.K1/=L;
    for(int i=start;i<=nu;i++){
        State g=i==nu?(.5/du)*(3*ray[i]-4*ray[i-1]+ray[i-2]):(.5/du)*(ray[i+1]-ray[i-1]);
        double c=exp(ray[i].h);
        o.G=max(o.G,sq(L*g.f/c));
        o.J+=((i==start||i==nu)?.5:1)*sq(ray[i].r)*c*du/L;
        double rr=i==nu?(2*ray[i].r-5*ray[i-1].r+4*ray[i-2].r-ray[i-3].r)/sq(du):
            (ray[i-1].r-2*ray[i].r+ray[i+1].r)/sq(du);
        o.geom=max(o.geom,-2*sq(L/c)*(rr-g.r*g.h)/ray[i].r);
        if(i==nu)o.ru=g.r*L/c;
    }
    o.balance=abs(o.J-(1+o.K1-o.K0));
    o.ok=1;return o;
}
