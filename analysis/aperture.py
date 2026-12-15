"""Offline aperture photometry and a 24 h two-level injection test on TESSCut.
Requires NumPy. Does not rerun the Sky Patrol calibration or simulate the CCD.
"""
import csv
import gzip
import math
from decimal import Decimal
import numpy as np
if __package__:
    from .tess import DATA, RULES, jumps, store
else:
    from tess import DATA, RULES, jumps, store

RADII=(1.5,2.,2.5)
WIDTHS=(1.4,2.,2.6)
AMPS=(.005,.01,.02,.05,.10)
PHASES=np.arange(288)*300+150
DAY=86400


def aperture(x,y,radius):
    # Integrate circular masks with 32x32 equal-area subcells per pixel.
    dx,dy=np.meshgrid(np.arange(11)-x,np.arange(11)-y)
    mask=(np.arange(32)+.5)/32-.5
    d=(dx[...,None,None]+mask[:,None])**2+(dy[...,None,None]+mask)**2
    disc=(d<=radius**2).mean(axis=(-2,-1))
    use=(dx**2+dy**2>=3.5**2)&(dx**2+dy**2<=5**2)
    basis=np.column_stack([np.ones(121),dx.ravel(),dy.ravel()])
    W=disc.ravel()
    # Subtract the value of an affine background fit in a fixed ring.
    W[use.ravel()]-=np.linalg.lstsq(basis[use.ravel()].T,basis.T@W,rcond=None)[0]
    assert abs(W@basis).max()<1.e-11
    return W


def gaussian(x,y,fwhm):
    # Infinite-plane normalization. No redistribution of light outside cutout.
    scale=2*math.sqrt(math.log(2))/fwhm
    def cells(a):
        return np.diff([math.erf((i-.5-a)*scale)/2 for i in range(12)])
    return np.outer(cells(y),cells(x)).ravel()


def frames(rows,sector):
    sub=[r for r in rows if int(r['sector'])==sector]
    with gzip.open(DATA/f'tess-pixels-{sector}.f32.gz','rb') as f:
        pix=np.frombuffer(f.read(),dtype='<f4').reshape(len(sub),2,121)[:,0]
    assert all(i==int(r['i']) and r['quality']=='0' for i,r in enumerate(sub))
    mask=[r['sky']=='0' for r in sub]
    times=np.array([float((Decimal(r['hjd'])-2458000)*86400) for r in sub])[mask]
    x,y=map(float,(sub[0]['x'],sub[0]['y']))
    assert np.all(np.diff(times)>0) and np.isfinite(pix[mask]).all()
    return times,pix[mask].astype(float),x,y


def templates(times,sector):
    # Exact integral of periodic box over one nominal cadence.
    w=600 if sector==46 else 200
    d=times[:,None]%DAY-PHASES
    def J(u):
        return np.floor(u/DAY)*(DAY/2)+np.minimum(u%DAY,DAY/2)
    model=(J(d+w/2)-J(d-w/2))/w
    assert model.min()>=-1e-10 and model.max()<=1+1e-10
    return model


def remove_offsets(times,U):
    out=U.copy()
    day=times//DAY
    for i in np.unique(day):
        sl=day==i
        out[sl]-=out[sl].mean(axis=0)
    return out


def jump_stats(times,flux,sector):
    assert flux.min()>0
    out=[]
    for i in range(288):
        q=np.sort(list(jumps(times,flux,sector,i)))
        n=len(q)
        m=math.ceil(.75*n)
        d=np.sort(np.maximum(q,1/q))[m-1]-1
        out.append((i,n,q[n-m],d))
    return np.array(out)


def sector_data(rows,s,images,curve):
    times,pix,x,y=frames(rows,s)
    masks=np.array([aperture(x,y,r) for r in RADII])
    f=pix@masks.T
    scale=np.median(f[:,1])
    M=templates(times,s)
    D=remove_offsets(times,M)
    cov=D.T@D
    dot=D.T@remove_offsets(times,f/scale)
    gains=masks@np.array([gaussian(x,y,w) for w in WIDTHS]).T
    # Check actual injection into all frames before photometry for one phase.
    for j,w in enumerate(WIDTHS):
        sample=pix+(.02*scale*M[:,36,None])*gaussian(x,y,w)
        assert abs(sample@masks.T-f-.02*scale*M[:,36,None]*gains[:,j]).max()<1e-9
    out={}
    med=np.median(pix,axis=0)
    for i,r in enumerate(RADII):
        for k in range(121):
            images.append((s,r,x,y,k%11,k//11,med[k],masks[i,k]))
        q=jump_stats(times,f[:,i],s)
        for k,n,u,d in q:
            curve.append((s,r,int(k),int(n),u,d))
        print(s,r,len(times),'median',round(np.median(f[:,i]),2),'delta %',round(100*q[:,3].max(),4),
              'response',np.round(gains[i],4))
        for j,w in enumerate(WIDTHS):
            g=gains[i,j]
            out[r,w]=(g*g*cov,g*dot[:,i],g)
    return out


def recover(sectors):
    for (r,w),(V46,z46,g46) in sectors[0].items():
        V91,z91,g91=sectors[1][r,w]
        V,z=V46+V91,z46+z91
        norm=np.sqrt(V.diagonal())
        assert norm.min()>0
        zero=z/norm
        floor=zero.max()
        null=zero.argmax()
        for a in AMPS:
            # All 288 phase shifts, using linearity of the image extraction.
            score=(z[:,None]+a*V)/norm[:,None]
            best=score.argmax(axis=0)
            peak=score.max(axis=0)
            fit=peak/norm[best]
            dt=(PHASES[best]-PHASES+DAY/2)%DAY-DAY/2
            valid=(peak>floor)&(abs(dt)<=600)&(abs(fit-a)<=.2*a)
            yield (r,w,a,g46,g91,null,z[null]/norm[null]**2,
                   int(valid.sum()),int((peak>floor).sum()),int((abs(dt)<=600).sum()),
                   np.median(fit),np.median(abs(dt)),np.max(abs(dt)))


def main():
    with (DATA/'tess-pixels.csv').open() as f:
        rows=list(csv.DictReader(f))
    images,curve=[],[]
    sectors=[sector_data(rows,s,images,curve) for s in RULES]
    results=list(recover(sectors))
    for r in RADII:
        q=np.array([row[4:] for row in curve if row[1]==r]).reshape(2,288,2)
        u=q[:,:,0].min(axis=0).max()
        print('radius',r,'max delta',q[:,:,1].max(),'limits',[(1+d)*u-1 for d in (.01,.02,.05)])
        for w in WIDTHS:
            sub=[row for row in results if row[:2]==(r,w)]
            print(w,'null peak',sub[0][5:7],'counts',[row[7] for row in sub])
    store('aperture','sector radius i n upper required',curve)
    store('aperture-image','sector radius x y ix iy median weight',images)
    store('aperture-test','radius fwhm amplitude gain46 gain91 null_i null_amp recovered above timed median_amp median_delay max_delay',results)


if __name__=='__main__':
    main()
