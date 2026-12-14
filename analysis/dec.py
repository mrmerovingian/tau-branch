"""A finite ingoing signal with a change of pressure law. Decimal precision on the pulse."""
from decimal import Decimal as D, localcontext
from math import sqrt,acos,asin,sin,cos
from autonomy import integral,root
from transit import save

H=D('.8')
Q=D('.9999')
S=D('1.02')
RI=D('1.015')
T=D('.001')
M=D('1e-16')


def beam(a):
    # Angle on the first ray is theta_i=-theta(R_i)+chi(1)-chi(a)
    # in units of sqrt(h). Rotate d cos(theta), d sin(theta) algebraically.
    gamma=(1-H*a*a).sqrt()
    surface=(1-H).sqrt()
    dc=1-H*RI
    ds=-(1-H*Q-dc*dc).sqrt()
    c=surface*gamma+H*a
    s=H.sqrt()*(gamma-a*surface)
    A=(1-(dc*c-ds*s))/H
    P=(dc*s+ds*c)/(H.sqrt()*A)
    return (D(0),A,P,A/gamma,P/gamma,gamma,-H*a/gamma,Q,D(0))


def ramp(y):
    if y<=0:return (0,0,0)
    if y>=1:return (1,0,0)
    return y**3*(10+y*(-15+6*y)),30*y*y*(1-y)**2,60*y*(1-y)*(1-2*y)


def evolve(bit,n=1,noise=D(0),mass=M):
    # a-grid: extended absorption zones plus the rest of the sphere.
    grid=[D('.019')+D(i)/(4000*n) for i in range(108*n)]
    grid+=[D('.046')+D(i)*D('.954')/(120*n) for i in range(120*n+1)]
    initial=[beam(a) for a in grid]
    sizes=(D('.01'),D('.005'))
    lower=(D('.02'),D('.04'))
    frac=(1-noise,noise) if not bit else (noise,1-noise)
    count=len(grid)
    def rhs(phase,state):
        out=[None]*count
        mprime=mass*ramp(phase)[1]
        depth=[D('1.1'),D('1.2')]
        for i in reversed(range(count)):
            a=grid[i]
            t,A,P,L,Z,gamma,J,q,G=state[i]
            r=a*A
            b=gamma-a*P
            if i==count-1:
                w=b
            else:
                delta=grid[i+1]-a
                w*=((Z+state[i+1][4])*delta/2).exp()
            chi=g=ga=D(0)
            for kind,share in enumerate(frac):
                if not share:continue
                top=lower[kind]+sizes[kind]+T
                if a>top:
                    chi+=share
                elif a>=lower[kind]-T:
                    alpha=1/(sizes[kind]*initial[i][3])
                    if a<top:
                        depth[kind]-=delta*(L/initial[i][3]+state[i+1][3]/initial[i+1][3])/(2*sizes[kind])
                    y=depth[kind]
                    value,first,second=ramp(y)
                    chi+=share*value
                    part=share*first*alpha
                    g+=part
                    ga+=part*(initial[i][4]-H*a/initial[i][5]**2)+share*second*alpha**2*L
            B=(1+a*a*P*P-gamma*gamma-r*r*q/A**4)/(2*r)
            pt=(q-r*(G+4*q/a)/(2*gamma*L))/A**4
            dt=T*w
            kick=mprime/(w*r)
            f=2*mprime*A**4/(w*r*r)
            out[i]=(dt,dt*P,(-kick*chi-dt*B)/a,dt*Z,dt*((L*B-Z*a*P+J)/r-L*pt),
                    -kick*chi,-kick*(L*g+chi*(Z-L*b/r)),f*g,
                    f*(ga+g*(2*L*b/r-4/a+Z)))
        return out
    steps=8*n
    delta=1/D(steps)
    state=initial
    def add(dz,h):
        return [tuple(x+h*y for x,y in zip(z,d)) for z,d in zip(state,dz)]
    for j in range(steps):
        phase=j*delta
        k1=rhs(phase,state)
        k2=rhs(phase+delta/2,add(k1,delta/2))
        k3=rhs(phase+delta/2,add(k2,delta/2))
        k4=rhs(phase+delta,add(k3,delta))
        state=[tuple(x+delta*(p+2*m+2*l+r)/6 for x,p,m,l,r in zip(*row))
               for row in zip(state,k1,k2,k3,k4)]
    rows=[]
    for a,u,v in zip(grid,initial,state):
        elapsed,A,P,L,Z,gamma,J,q,G=v
        e=(1-gamma**2)/(a*a)
        k=A*(P*P+e)+q/A
        B=L*gamma-A
        Dp=gamma*Z-P
        de=-2*e-2*gamma*J/a
        dk=(P*P+e-q/A**2)*B + A*(2*P*Dp+de)+a*G/A
        rho=(P*P+e)/A**2+2*(P*Z-J/a)/(A*L)
        pt=(q-a*A*(G+4*q/a)/(2*gamma*L))/A**4
        rows.append(dict(a=a,A=A,P=P,elapsed=elapsed,deficit=u[5]-gamma,delta_q=q-Q,
                         delta_e=e-H,delta_k=k-2,De=de,Dk=dk,Dq=a*G,DA=B,DP=Dp,
                         dec_margin=rho-max(abs(pt),q/A**4)))
    return rows


def series():
    tab=[];profiles=[]
    with localcontext() as ctx:
        ctx.prec=36
        cases=[(b,n,0,M) for n in (1,2,4) for b in (0,1)]
        cases+=[(b,2,q,M) for q in ('.2','.5') for b in (0,1)]+[(0,2,0,D(0)),(0,2,0,M/2)]
        for bit,n,q,m in cases:
            rows=evolve(bit,n,D(q),m)
            detector=[p for p in rows if D('.034')<=p['a']<=D('.036')]
            middle=next(p for p in detector if p['a']==D('.035'))
            f=lambda key:max(abs(p[key]) for p in rows)
            tab.append(dict(bit=bit,n=n,noise=q,mass=m,signal=middle['deficit'],
                low=min(p['deficit'] for p in detector),high=max(p['deficit'] for p in detector),
                DA=f('DA'),DP=f('DP'),De=f('De'),Dk=f('Dk'),Dq=f('Dq'),
                delta_q=f('delta_q'),match_error=rows[-1]['delta_k']-2*m,
                surface=rows[-1]['A'],dec_margin=min(p['dec_margin'] for p in rows)))
            if n==4:
                profiles.extend(dict(bit=bit,**row) for row in rows[:108*n+1:2])
            print(bit,n,m,q,float(middle['deficit']),float(tab[-1]['match_error']),flush=True)
    save('dec-pulse.csv',tab)
    save('dec-profile.csv',profiles)


def background():
    h=float(H);q=float(Q);S0=float(S)
    ko=2-4*q/(3*S0);lam=q/(3*S0**4);d=sqrt(1-h*q)
    inner=lambda r:acos((1-h*r)/d)/sqrt(h)
    outer=lambda r:sqrt(ko/r+lam*r*r-h)
    switch=inner(S0)
    def eta(a):
        return inner(a) if a<S0 else switch+integral(lambda x:1/((S0+x)*outer(S0+x)),a-S0,512)
    chi=asin(sqrt(h))/sqrt(h)
    end=switch+integral(lambda y:1/sqrt(lam*S0**2+ko*y**3/S0-h*y*y),1,1024)
    station=(ko/(2*lam))**(1/3)
    rc=root(lambda r:ko/r+lam*r*r-1,station,2)
    recorded=chi-inner(float(RI))
    event=dict(chi=chi,station=station,r_minus=.99,r_plus=1.01,r_cos=rc,bounce=(1-d)/h,
               eta_minus=inner(.99),eta_plus=inner(1.01),eta_entry=-inner(float(RI)),
               eta_infty=end,eta_arrival=recorded,eta_start=end-chi,eta_limit=inner(.99)+chi,
               eta_deposit0=recorded-asin(.025*sqrt(h))/sqrt(h),
               eta_deposit1=recorded-asin(.0425*sqrt(h))/sqrt(h))
    save('dec-events.csv',[event])
    # Parametric background timeline with the pressure change as an exact node.
    rows=[]
    for j in range(-120,241):
        r=((1-d*cos(sqrt(h)*switch*j/120))/h if j<=120 else S0+(j-120)*.01)
        u=switch*j/120 if j<=120 else eta(r)
        if j<=120:
            V=2/r-q/r**2;p=-q/r**4
        else:
            V=ko/r+lam*r*r;p=-3*lam
        rho=3*V/(r*r)
        rows.append(dict(eta=u,r=r,f=1-V,rho=rho,p=p,nec=rho+p,sec=rho+3*p))
    save('dec-background.csv',rows)
    print(event,flush=True)


if __name__=='__main__':
    background()
    series()
