"""Finite-dimensional limits for two independent components of the initial field.
The sampled search supplies lower estimates. It does not certify global optimality.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
import csv
import math
import numpy as np
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parents[1]


@lru_cache(None)
def nodes(n):
    v, w = leggauss(n)
    return (v+1)/2, w/2


@lru_cache(None)
def angles(n):
    v, w = nodes(n)
    return np.sin(v*math.pi/2)**2, w


@lru_cache(None)
def space(n):
    v, w = nodes(n)
    return np.sin(v*math.pi/2)**2, w*np.sin(v*math.pi)*math.pi/2


def regular(z, h, t, m):
    """Dimensionless regular responses at the end of a rectangle of side lengths z, h."""
    z,h = np.asarray(z),np.asarray(h)
    q, weights = angles(m)
    R = t+z+h
    u, v = z/R, h/R
    F = np.sqrt(1+(z*h/(t*R))[..., None]*q)
    def average(a):
        return a*np.sum(weights/(F+np.sqrt(np.maximum(0,1-a))[..., None]), axis=-1)
    return average(v), average(u)


def responses(z,h,rho,a,zone,m):
    t = rho*rho
    p,w = regular(z,h,t,m)
    jump = rho/np.sqrt(t+z+h)
    if zone=='L':
        p += jump
    elif zone=='R':
        w += jump
    elif zone=='C':
        p0,w0 = regular(z-a,np.maximum(0,h-(1-t-a)),1.,m)
        p -= rho*p0
        w -= rho*w0
    else:
        raise ValueError(zone)
    return p,w


def costs(rho,M,a,I,l,n=40,m=24):
    """Gauss quadrature split at both kinks and both sign transitions."""
    a,I,l = np.broadcast_arrays(*map(np.asarray,(a,I,l)))
    D,H = 1-rho*rho,4*M*M-1
    C,d = D-a,a+I
    x,v = space(n)
    def segment(lo,hi,zone,linear):
        length = hi-lo
        if not np.any(length>0):
            return np.zeros_like(length)
        z = lo[...,None]+length[...,None]*x
        if zone=='R':
            h = C[...,None]*(1-x)
        elif linear:
            h = C[...,None]+np.maximum(0,l[...,None]-z)
        else:
            h = C[...,None]+np.zeros_like(z)
        p,w = responses(z,h,rho,a[...,None],zone,m)
        return length*np.sum(4*(p*p+w*w)**2*v,axis=-1)
    cut = np.minimum(l,a)
    L = segment(np.zeros_like(a),cut,'L',True)+segment(cut,a,'L',False)
    cut = np.maximum(a,l)
    J = segment(a,cut,'C',True)+segment(cut,d,'C',False)
    R = 4*(H-I)+segment(d,d+C,'R',True)
    return L,J,R


def ratio(rho,M,xyz,n,m):
    a = xyz[:,0]*(1-rho*rho)
    I = xyz[:,1]*(4*M*M-1)
    l = xyz[:,2]*(a+I)
    L,J,R = costs(rho,M,a,I,l,n,m)
    return ((np.sqrt(L)+np.sqrt(R))**2+2*J)**.25/rho


def search(rho,M,grid=9,n=28,m=18):
    # Repeated local refinement from a grid, retaining several neighborhoods.
    step = 1/(grid-1)
    seed = np.linspace(0,1,grid)
    pts = np.array(list(product(seed,repeat=3)))
    offsets = np.array(list(product([-1.,0.,1.],repeat=3)))
    for k in range(25):
        val = np.concatenate([ratio(rho,M,p,n,m) for p in np.array_split(pts,math.ceil(len(pts)/100))])
        selected = []
        for i in np.argsort(-val):
            if not any(max(abs(pts[i]-q))<step*1.4 for q in selected):
                selected.append(pts[i])
                if len(selected)==5:
                    break
        if k==24:
            break
        step *= .5
        pts = np.unique(np.clip((np.array(selected)[:,None,:]+step*offsets).reshape(-1,3),0,1),axis=0)
    x,y,z=selected[0]
    a,I=x*(1-rho*rho),y*(4*M*M-1)
    return float(a),float(I),float(z*(a+I)),float(max(val))


# Fixed admissible candidates, including all three nonempty intervals.
CASES = [
    (0.5,1.,0.75,0.,0.5057258),
    (0.5,0.51,0.3913701,0.,0.3913701),
    (0.1,2.,0.99,9.516814,0.0202291),
    (0.35,0.9,0.5,0.6,0.77),
]


def profile(rho,M,a,I,l,n=96,m=64):
    # A, domain and the two slope changes in (3).
    from coefficient import optimize
    t = rho**2
    D,H = 1-t,4*M*M-1
    C,d,U = D-a,a+I,D+H
    assert 0<=a<=D and 0<=I<=H and 0<=l<=d
    L,J,R = costs(rho,M,a,I,l,n,m)
    assert L>0 and R>0
    A = math.sqrt(L)+math.sqrt(R)
    B = A*A+2*J
    scale = [A/(B*math.sqrt(L)),2/B,A/(B*math.sqrt(R))]
    old = optimize(rho,M)[2]
    new = B**.25/rho
    row = dict(M=M,rho=rho,a=a,I=I,l=l,zero=old,trial=new,ratio=new/old,
               left=L*scale[0],middle=J*scale[1],right=R*scale[2],
               r1=math.sqrt(1-a+l),atom1=0.,r2=math.sqrt(1+I),atom2=0.)
    points = [[0.,0.]]
    current = 0.
    x,wt = space(n)
    zones = [('L',0,a),('C',a,d),('R',d,U)]

    for j,(zone,start,end) in enumerate(zones):
        cut = min(max(l if j<2 else D+I,start),end)
        for flat,lo,hi in ((True,start,cut),(False,cut,end)):
            if hi<=lo:
                continue
            if j==2:
                height = lambda z: np.maximum(0,D+I-z)
            else:
                height = lambda z: C+np.maximum(0,l-z)
            base = points[-1][1]
            initial = t+lo+height(lo)
            if abs(points[-1][0]-initial)>1.e-12:
                points.append([initial,base])
            u = np.linspace(lo,hi,2 if flat else 81)[1:]
            z = lo + (u-lo)[:,None]*x
            p,w = responses(z,height(z),rho,a,zone,m)
            values = (u-lo)*np.sum(4*(p*p+w*w)**2*wt,axis=1)*scale[j]
            current += (hi-lo)*np.sum(4*(w[-1]**4-p[-1]**4)*wt)*scale[j]
            if flat:
                row['atom1' if j<2 or l==d else 'atom2'] += values[-1]
            points.extend(zip(t+u+height(u),base+values))
    assert abs(points[-1][1]-1)<1.e-10
    row.update(current=current,incoming=(1+current)/2)
    return row,points


def table():
    import json
    rows = []
    for args in CASES:
        row,points = profile(*args)
        data = {k:round(float(v),10) for k,v in row.items()}
        print(data)
        data['points'] = [[round(float(x),10),round(float(y),10)] for x,y in points]
        rows.append(data)
    with (ROOT/'data'/'dual.csv').open('w',newline='',encoding='utf-8') as f:
        writer = csv.DictWriter(f,fieldnames=list(row),extrasaction='ignore',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    (ROOT/'assets'/'dual-data.js').write_text('window.dualCases = '+json.dumps(rows)+';\n',encoding='utf-8')


if __name__=='__main__':
    table()
