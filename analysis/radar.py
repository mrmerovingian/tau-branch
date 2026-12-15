"""Radial radar strip in spherical Einstein-Maxwell-scalar gravity, 8 pi G = 1."""
import csv
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TARGET = np.sqrt(2)*np.log((3+np.sqrt(5))/4)
SCALES = [2.**(-i) for i in range(5,14)]


def positive(x,b):
    # Smoothed positive part and derivative, including the small negative tail.
    z=np.hypot(x,b)
    h=.5*(z+abs(x))
    value=np.where(x<0, .25*b*b/h, h)
    return value, value/z


class Profile:
    def __init__(self, critical, parameter):
        self.critical, self.a=critical,parameter
        if critical:
            self.r0,self.r1,self.lam,self.q2,self.width=1.1,.9,.5,.5,1/32
        else:
            self.r0,self.r1,self.lam,self.q2,self.width=2.,1.25,1.,0.,parameter

    def source(self,r):
        if self.critical:
            return .5*((r-1)*(r+1)/r)**2
        return r*r-1

    def vacuum(self,r):
        return (r-1.5)*((r*r+1.5*r+2.25)/3-1)

    def obstacle(self,r):
        return (self.a*(1+6*self.a)*self.source(r))**2/r

    def axis(self,r):
        """Return A and D_y. D_y >= 0 realizes the radial constraints."""
        a=self.a
        F=self.source(r)
        if self.critical:
            z=r-1
            return z**4+a*a*(1.1-r), F-4*z**3+a*a
        S=self.obstacle(r)
        v=self.vacuum(r)
        floor=.5*a*a
        offset=positive(self.obstacle(2.)-self.vacuum(2.),floor)[0]
        _,grad=positive(S-v,floor)
        A=np.maximum(S,v)+positive(-abs(S-v),floor)[0]-offset
        return A, grad*(F-S*(4*r/F-1/r))

    def velocity(self,r):
        A,d=self.axis(r)
        return np.sqrt(A/r),np.sqrt(2*d)/r

    def radii(self):
        if self.critical:
            return np.array([1.1,1.06,1.025,1.005,1.001,1.,.999,.995,.975,.94,.9])
        return np.array([2.,1.8,1.6,1.52,1.501,1.5,1.499,1.49,1.45,1.4,1.35,1.3,1.25])

    def quadrature(self, order):
        center=1. if self.critical else 1.5
        scale=np.sqrt(self.a) if self.critical else self.a**2
        edges=scale*2.**np.arange(-3,32)
        knots=np.unique(np.clip(center+np.r_[-edges[::-1],0,edges],self.r1,self.r0))
        x,w=np.polynomial.legendre.leggauss(order)
        dr=np.diff(knots)[:,None]/2
        r=knots[:-1,None]+dr*(1+x[None,:])
        A,d=self.axis(r)
        assert np.all(A>0) and np.all(d>=0)
        j,p=self.velocity(r)
        dt=w[None,:]*dr/j
        K=(A+r)/r**3
        q=self.q2/r**4
        perp=(K-self.lam-q)/2+p*p/4
        parallel=p*p/2-K+2*q
        speed=np.sqrt(self.axis(self.r0)[0]/self.r0)
        T=np.sum(dt)
        length=np.sum(p*dt)
        H=self.width*np.sum(dt/r**2)
        J=self.r1*(1/self.r0+speed*H/self.width)
        return [T,length,self.width*length,H,J,np.max(np.maximum(abs(perp),abs(parallel)))]

    def sample(self):
        if self.critical:
            y=np.linspace(-1,1,151)
            r=1+.1*np.sign(y)*abs(y)**2
        else:
            r=np.linspace(self.r1,self.r0,151)
        A,d=self.axis(r)
        j,p=self.velocity(r)
        return np.stack((r, j, p, self.width*p/j),-1).round(10).tolist()


def side(model,n):
    """Null characteristic trapezoid in x. Each column starts on a different axial window."""
    L=model.width
    h=L/n
    centers=model.radii()
    r0=np.empty((len(centers),2*n+1))
    r0[:,n]=centers
    def f(r):
        return -model.velocity(r)[0]
    for d in (-1,1):
        step=d*h
        for i in range(n):
            u=r0[:,n+i*d]
            k1=f(u)
            k2=f(u+step*k1/2)
            k3=f(u+step*k2/2)
            k4=f(u+step*k3)
            r0[:,n+(i+1)*d]=u+step*(k1+2*k2+2*k3+k4)/6
    j,p=model.velocity(r0)
    U=np.stack([r0,np.zeros_like(j)])  # r, sigma
    plus=np.stack([-j,0*j,p])         # d_x+d_tau of r, sigma, phi
    minus=-plus                       # d_x-d_tau
    def source(U,plus,minus):
        r,s=U
        e=np.exp(2*s)
        K=(e-plus[0]*minus[0])/r**2
        q=model.q2/r**4
        return np.stack([r*(K-e*(model.lam+q)), -K+2*q*e-.5*plus[2]*minus[2],
                         -(plus[0]*minus[2]+minus[0]*plus[2])/r])
    def flux(U):
        return np.exp(2*U[1,:,0])*model.source(U[0,:,0])
    def trap(plus,minus):
        return np.minimum(np.min(-plus[0],axis=1),np.min(minus[0],axis=1))
    minimum=trap(plus,minus)
    start=-plus[0,:,n].copy()
    prev=flux(U)
    predicted=U[0,:,0]*minus[0,:,0]
    residual=np.zeros_like(start)
    for step in range(n):
        N=source(U,plus,minus)
        a=plus[:,:,2:]+h*N[:,:,2:]/2
        b=minus[:,:,:-2]+h*N[:,:,:-2]/2
        u=U[:,:,1:-1]+h*(plus[:2,:,1:-1]+minus[:2,:,1:-1])/4
        m=N[:,:,1:-1]
        for _ in range(5):
            P=a+h*m/2
            M=b+h*m/2
            next_u=u+h*(P[:2]+M[:2])/4
            m=source(next_u,P,M)
        plus,minus,U=P,M,next_u
        now=flux(U)
        predicted=predicted-h*(prev+now)/2
        prev=now
        residual=np.maximum(residual,abs(U[0,:,0]*minus[0,:,0]-predicted))
        minimum=np.minimum(minimum,trap(plus,minus))
    return np.stack((centers,minimum,minus[0,:,0]/start,residual,U[0,:,0],U[1,:,0]),-1)


def table(name,header,rows):
    with (ROOT/'data'/name).open('w',newline='',encoding='utf-8') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    rows,checks,samples=[],[],[[],[]]
    for c in (0,1):
        for scale in SCALES:
            profile=Profile(c,scale)
            row=profile.quadrature(48)
            rows.append([c,scale,profile.width]+row)
            for n in (32,64):
                values=side(profile,n)
                checks.extend([[c,scale,n,*v] for v in values])
            samples[c].append(dict(a=scale,L=profile.width,stats=row,
                                   profile=profile.sample(),edges=values[:,:3].tolist()))
        print('case',c,'first/last:',rows[-len(SCALES)],rows[-1])
    table('radar-axis.csv','critical parameter half_width time field_change scaled budget Jacobi peak_sampled_tide',rows)
    table('radar-strip.csv','critical parameter N radius min_trap edge_ratio cross_error edge_r edge_sigma',checks)
    (ROOT/'assets/radar-data.js').write_text(
        'window.radar57='+json.dumps(samples,allow_nan=False,separators=(',',':'))+';\n',encoding='utf-8')
    print('target',TARGET,'diamonds',len(checks),'minimum trap',min(v[4] for v in checks))


if __name__=='__main__':
    main()
