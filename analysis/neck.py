"""Homogeneous cap, exact radial constraints and first variation in supplement 29."""
from math import sqrt, exp, tan, sin, cos, atan, pi, log
import csv
import json
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BETA = .05
L = 3*BETA**2
ALPHA = BETA**2/10
C = (1-BETA**2)*(1+ALPHA**2)
CHI = pi/2+.8
CHI_E = 1.55
READ = 1.552
XI_S = .002
XI_E = .052
P = .15


def step(t):
    if t<=0: return 0.
    if t>=1: return 1.
    x,y=exp(-1/t),exp(-1/(1-t))
    return x/(x+y)


def csvfile(name, header, rows):
    with (ROOT/'data'/('neck-'+name+'.csv')).open('w',newline='',encoding='utf-8') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow(header.split())
        for row in rows:
            w.writerow([format(v,'.15g') for v in row])


def root(fn,lo,hi):
    if fn(lo)*fn(hi)>0:
        raise ArithmeticError((lo,hi,fn(lo),fn(hi)))
    positive=fn(lo)>0
    for _ in range(56):
        mid=(lo+hi)/2
        if (fn(mid)>0)==positive: lo=mid
        else: hi=mid
    return (lo+hi)/2


def rk(t,y,h,f):
    k=f(t,y)
    p=f(t+.5*h,y+.5*h*k)
    u=f(t+.5*h,y+.5*h*p)
    return y+h/6*(k+2*p+2*u+f(t+h,y+h*u))


def angles():
    with mp.workdps(36):
        b=mp.mpf(1)/20
        a=b**2/10
        fun=lambda v:mp.sqrt((mp.cos(v)**2+a*a)/(mp.cos(v)**2+a*a*b*b))
        return float(mp.quad(fun,[0,mp.mpf('.1')])),float(mp.quad(fun,[0,1,mp.pi/2-4*a,mp.pi/2]))


def kb(q):
    B=BETA**2+C*q*q/(q*q+ALPHA**2)
    return 1-C*ALPHA**2*q*q/(B*(q*q+ALPHA**2)**2)


def initial():
    q=cos(.1)
    z=-atan(tan(.1)*sqrt((q*q+BETA**2*ALPHA**2)/(q*q+ALPHA**2)))
    return np.array([q,z,q,z])


def law(xi,y):
    q,z,qb,zb=y
    d=step(xi/XI_S)
    return kb(qb)*(1-d)+(-2+L*(cos(z)/q)**2)*d


def early(xi,y):
    q,z,qb,zb=y
    return np.array([q*tan(z),-law(xi,y),qb*tan(zb),-kb(qb)])


def late(t,y):
    q,z=y
    return np.array([-q*tan(z),kb(q)])


def stiff_history():
    h=.00001
    y=initial()
    seq=[]
    for i in range(75501):
        seq.append((h*i,1/y[0],y[1],law(h*i,y)))
        y=rk(h*i,y,h,early)
    return np.array(seq).T


def cap(hist, I):
    xi,a,z,k=hist
    j=np.searchsorted(xi,XI_S)
    xic=float(np.interp(1,z[j:],xi[j:]))
    ac=float(np.interp(xic,xi,a))
    Bc=1/(ac*cos(1))**2
    rc=ac*sin(CHI)
    # Integral of d log a / d chi. Only the smooth start needs quadrature.
    with mp.workdps(26):
        def ramp(x):
            s=10*(x+mp.mpf('.1'))
            if s<=0: return 0
            if s>=1: return mp.mpf('.15')+mp.tan(x)
            return (mp.mpf('.15')+mp.tan(x))/(1+mp.exp(1/s-1/(1-s)))
        inc=float(mp.quad(ramp,[-mp.mpf('.1'),0]))
    def cut(chi):
        x=chi-pi/2
        if x>=0:
            af=ac*cos(.8)/cos(x)*exp(P*(x-.8))
        else:
            if x<=-.1:
                add=inc
            else:
                # Smooth trapezoid on the partial ramp.
                u=np.linspace(x,0,201)
                add=np.trapezoid([(P+tan(e))*step(10*(e+.1)) for e in u],u)
            af=ac*cos(.8)*exp(-P*.8-add)
        assert a[-1]<af<=a[j]
        xf=float(np.interp(af,a[j:][::-1],xi[j:][::-1]))
        zz=float(np.interp(xf,xi,z))
        tilt=(P+tan(x))*step(10*(x+.1))/tan(zz) if x>-.1 else 0.
        gamma=1/sqrt(1-tilt*tilt)
        v=gamma*(tan(zz)*sin(chi)+tilt*cos(chi))
        g=gamma*(cos(chi)+tilt*tan(zz)*sin(chi))
        return -I-xf,af,zz,tilt,af*sin(chi),v,g
    return xic,ac,Bc,rc,cut


def layer(rc,Bc,cut,eps,steps):
    # Scalar-only V=0 transition. Continue the analytic cap a small distance.
    def jet(y):
        r=rc+eps*y
        chi=CHI+log(r/rc)/P
        _,a,z,p,_,v,g=cut(chi)
        B=1/(a*cos(z))**2
        pi0=sqrt(6*(B-BETA**2)/(1-p*p))
        return v, pi0, pi0*p/g,step(y)
    jets=[jet(i/(2*steps)) for i in range(2*steps+1)]
    m0=(Bc-BETA**2)*rc**3/2
    r1=rc+eps
    def run(h,save=False):
        pf=-sqrt(6*(h*h-BETA**2))
        m=m0
        table=[]
        def values(i,mm):
            r=rc+eps*i/(2*steps)
            v0,p0,w0,d=jets[i]
            v=(1-d)*v0+d*h*r
            p=(1-d)*p0+d*pf
            w=(1-d)*w0
            g2=1-2*mm/r-BETA**2*r*r+v*v
            der=r*r*((p*p+g2*w*w)/4-v*p*w/2)
            return der,(r,mm,v,sqrt(g2),p,w,v*v-g2)
        dr=eps/steps
        for i in range(0,2*steps,2):
            k,row=values(i,m)
            if save: table.append(row)
            p=values(i+1,m+k*dr/2)[0]
            u=values(i+1,m+p*dr/2)[0]
            t=values(i+2,m+u*dr)[0]
            m+=dr*(k+2*p+2*u+t)/6
        if save:
            table.append(values(2*steps,m)[1])
            return table
        return 2*m/r1**3+BETA**2-h*h
    hb=sqrt(Bc)
    h=root(run,hb*.99,hb*1.01)
    return h,run(h,True)


def wave(n,I):
    h=XI_S/n
    pivot=26*n
    end=776*n
    seq=np.empty((end+1,3))
    y=initial()
    for i in range(pivot+1):
        seq[pivot-i]=[y[0],y[1],law(h*i,y)]
        y=rk(i*h,y,h,early)
    y=initial()[:2]
    for i in range(1,end-pivot+1):
        y=rk((i-1)*h,y,h,late)
        seq[pivot+i]=[y[0],y[1],kb(y[0])]
    q,z,k=seq.T
    p=2*BETA**2/q**2-(1+k)/np.cos(z)**2
    v=np.sin(h*np.arange(end+3))*np.array([step((.005-abs(i*h-CHI_E))/.002) for i in range(end+3)])/q[0]**2
    old,cur=np.zeros_like(v),h*v
    integral=0.
    for i in range(1,end):
        # Only the past domain of dependence of the central derivative is required.
        integral+=h*p[i]*cur[end-i]
        j=end-i+2
        old[1:j]=cur[2:j+1]+cur[:j-1]-old[1:j]-h*h*p[i]*cur[1:j]
        old,cur=cur,old
    clock=np.trapezoid(1/q,dx=h)
    gain=q[-1]*(v[end]-integral)
    return (n,h,clock,q[-1],q[-1]*v[end],q[-1]*integral,gain,q[-1]*cur[1]/h),seq

def main():
    I,J=angles()
    hist=stiff_history()
    xi,a,z,k=hist
    xic,ac,Bc,rc,cut=cap(hist,I)
    z0=cut(0)[2]
    chi_A=pi/2-z0
    r_A=cut(chi_A)[4]
    eta_s=-I-XI_S
    eta_E=-I-XI_E
    eta_c=-I-xic
    print('I eta+ eta_s eta_E eta_c',I,J,eta_s,eta_E,eta_c)
    print('chi_A r_A dLambda',chi_A,r_A,L*r_A*r_A)
    caprows=[(c,*cut(c)) for c in sorted([i*CHI/400 for i in range(401)]+[chi_A,pi/2])]
    csvfile('cap','chi eta a Z tilt r nr Gamma',caprows)
    print('center, seam',cut(0),cut(CHI))
    print('B_c',Bc)
    bridge=[]
    for eps in [1e-4,5e-5,1e-5]:
        for steps in [50,100,200]:
            hub,table=layer(rc,Bc,cut,eps,steps)
            bridge.append((eps,steps,hub,min(r[3] for r in table),min(r[-1] for r in table),table[-1][3]-1))
    csvfile('matching','width steps H_exterior min_Gamma min_nr2_minus_Gamma2 Gamma_residual',bridge)
    csvfile('layer','r m nr Gamma normal_phi phi_r nr2_minus_Gamma2',table)
    print('matching',bridge[-1])
    # Intersect the outgoing ray from the carrier with eta=0. Follow the opposite null beam to the initial slice.
    cp=CHI_E-(XI_E-XI_S)
    cq=cp-eta_s
    ca=root(lambda c:c+cut(c)[0]-cq,cq,CHI)
    ea,aa,za,tilt,ra,va,ga=cut(ca)
    # L=q^2(d_eta-d_chi). K=(d_eta+d_chi)/2, g(L,K)=-1.
    factor=aa*sqrt((1-tilt)/(1+tilt))
    print('crossing',cp,cq,'foot',ca,ea,ra,va+ga,va-ga,'normalization',factor)
    c0=root(lambda c:c+cut(c)[0]-cp-eta_s,cp,CHI)
    # The outgoing segment intersects this family between eta_s and 0.
    def a_late(t):
        state=initial()[:2]
        step_t=(t+I)/100
        for idx in range(100):
            state=rk(idx*step_t,state,step_t,late)
        return 1/state[0]
    initial_beams=[]
    for c in np.linspace(c0,ca,121):
        t0,a0,z0,v0,rs,ns,gs=cut(c)
        xq=(c+t0-cp+eta_s)/2
        co=cp+xq-eta_s
        ao=float(np.interp(-I-xq,xi,a)) if xq<=-I else a_late(xq)
        initial_beams.append((c,t0,rs,ns-gs,xq,co,ao*sin(co),rs/(ns-gs)))
    csvfile('past','chi_start eta_start r_start d_minus eta_intersection chi_intersection r_intersection past_bound',initial_beams)
    # A0 to S is entirely in the V=0 branch. X11 is an identity at nonzero flux.
    t0,a0,z0,v0,r0,n0,g0=cut(c0)
    h0=a0*sqrt((1-v0)/(1+v0))
    def chord(n):
        times=np.linspace(t0,eta_s,n+1)
        scale=np.interp(-I-times,xi,a)
        zz=np.interp(-I-times,xi,z)
        r=scale*np.sin(cp+eta_s-times)
        dl=scale**2/h0
        aff=np.zeros(n+1)
        aff[1:]=np.cumsum((dl[:-1]+dl[1:])*.5*(eta_s-t0)/n)
        length=aff[-1]
        b=r[-1]
        k_end=scale[-1]*(tan(zz[-1])*sin(cp)+cos(cp))/(2*h0)
        linear=r0+(b-r0)*aff/length
        gap=r-linear
        head=1-L*(r0*r0+r0*b+b*b)/3
        penalty=L*np.trapezoid((2*linear+gap)*gap*dl,times)
        start=r0*(n0+g0)
        finish=-2*b*k_end
        past_limit=r0/(n0-g0)
        return (n,r0,b,length,past_limit,past_limit/(past_limit+length),
                head,start,finish,penalty,length*head-start-finish-penalty)
    chord_rows=[chord(n) for n in (200,400,800,1600,3200)]
    csvfile('chord','n a b L past_upper x_upper head start finish penalty residual',chord_rows)
    print('chord',chord_rows[-1])
    # Trapezoidal quadrature with a refined stiff segment and smooth switch.
    def beam(n):
        times=np.concatenate([np.linspace(ea,eta_s,6*n,endpoint=False),np.linspace(eta_s,-I,n,endpoint=False),np.linspace(-I,0,n+1)])
        y=initial()[:2]
        future=[(1/y[0],y[1],kb(y[0]))]
        for i in range(n):
            y=rk(i*I/n,y,I/n,late)
            future.append((1/y[0],y[1],kb(y[0])))
        pts=np.column_stack([np.interp(-I-times[:-n-1],xi,vec) for vec in [a,z,k]])
        radius,zray,kray=np.vstack([pts,future]).T
        rr=radius*np.sin(cq-times)
        B=1/(radius*np.cos(zray))**2
        V=(2+kray)*B-L
        dl=radius**2/factor
        cross=np.trapezoid((1-(L+V)*rr**2)*dl,times)
        loss=np.trapezoid(rr*(1-kray)*B*factor,times)
        duration=np.trapezoid(dl,times)
        return (n,ra,va+ga,va-ga,duration,cross,loss,
                cross-ra*(va+ga)+sin(cq)*cos(cq)/factor,loss-(va-ga)-factor*cos(cq))
    bdata=[beam(n) for n in (100,200,400,800)]
    csvfile('beam','n r_initial d_plus d_minus affine_length cross_integral focus_integral residual_cross residual_focus',bdata)
    print('beam residuals',bdata[-1])
    results=[]
    for n in [5,10,20,40]:
        row,seq=wave(n,I)
        results.append(row)
        print('wave',row)
    csvfile('response','n step proper_read q_read direct scattering gain gain_axis',results)
    q,zv,kv=seq.T
    sampled=np.column_stack([np.arange(1553)*.001,q[::20],zv[::20]])
    data={'cap':[[chi,eta,nr+gamma,nr-gamma,scale] for chi,eta,scale,_,_,_,nr,gamma in caprows],
          'path':sampled.tolist(),
          'R':r_A,'beams':initial_beams,'I':I,'future':J,'foot':ca,'seam':eta_c,'gain':results[-1][-2],
          'clock':results[-1][2],'cross':bdata[-1][5],'cost':bdata[-1][6]}
    def compact(o):
        if isinstance(o,dict):return {k:compact(v) for k,v in o.items()}
        if isinstance(o,(list,tuple)):return [compact(t) for t in o]
        return round(float(o),10)
    (ROOT/'assets/neck-data.js').write_text('window.neck76 = '+json.dumps(compact(data),separators=(',',':'))+';\n')


if __name__=='__main__':
    main()
