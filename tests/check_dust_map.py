"""Reconstruct physical patches and check a dual bound without SciPy."""
from math import cos, radians, fsum, isclose
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from dust_radii import records, radius, heat


def envelope(lines):
    # Upper convex piecewise-linear function of the angular variable.
    stack = []
    for m,c in sorted(lines):
        while stack:
            a,b,start = stack[-1]
            if a==m:
                stack.pop()
                continue
            x=(b-c)/(m-a)
            if x<=start:
                stack.pop()
            else:
                break
        stack.append((m,c,x if stack else -1e100))
    area=0.
    for i,(m,c,x) in enumerate(stack):
        l=max(0.,x)
        r=min(1.,stack[i+1][2]) if i+1<len(stack) else 1.
        if r>l:
            area+=(r-l)*(c+m*(r+l)/2)
    return area


def test(open_sky=False):
    rows=records('dust-radii-open' if open_sky else 'dust-radii-map')
    patches=records('dust-radii-sectors' if open_sky else 'dust-radii-patches')
    seen=0
    assert len(rows)==(18 if open_sky else 24)
    for r in rows:
        tags=('origin','mode','mix','step','n')+(('angle',) if open_sky else ())
        width=cos(radians(float(r.get('angle',0))))
        start=(1-width)/2
        p=[s for s in patches if all(r[k]==s[k] for k in tags)]
        seen+=len(p)
        n=int(r['n'])
        assert all(sum(float(s['share']) for s in p if int(s['i'])==i)<1+1e-9 for i in range(n))
        source=next(s for s in records('dust-radii-source') if s['origin']==r['origin'])
        x=next(s for s in records('dust-radii') if s['mode']==r['mode'] and s['id']==source['id'])
        L=10**float(source['logL'])
        z=float(x['z'])
        a,b=(float(x[k])/float(source['relative']) for k in ('x1','x2'))
        t1,t2=(float(x[k]) for k in ('t1','t2'))
        components={}
        lines=[(0.,0.)]
        l,h1,h2=(float(r[k]) for k in ('lam','h1','h2'))
        for beta in range(1+2*int(r['mix'])):
            for T in range(400,1801,int(r['step'])):
                P,D,Q,F=heat(z,T,beta)
                lag=radius(L,T,beta)*(1+z)
                components[beta,T]=(P,D,Q,F,lag)
                slope=2*lag*(h1*D/t1+h2*F/t2)
                lines.append((width*slope,P/a*(1+l)-l*Q/b-h1*D-h2*F+start*slope))
        if not p:
            assert open_sky and float(r['dust'])==0
            assert 0<=width*envelope(lines)<.002
            assert float(r['upper'])+1e-8>=width*envelope(lines)
            continue
        totals=[]
        for s in p:
            i=int(s['i'])
            c=width*float(s['share'])/n
            assert 0<=i<n and c>0
            P,D,Q,F,lag=components[int(s['beta']),int(s['T'])]
            delay=lag*(2*start+width*(2*i+1)/n)
            totals.append([c*j for j in (1,P,Q,D,F,delay*D,delay*F)])
        cover,u,v,d,f,dt,ft=map(fsum,zip(*totals))
        fraction=1-float(r['bg'])
        for calc,target in [(cover,float(r['cover'])),(u/a,fraction),(v/b,fraction),
                            (dt/d,t1),(ft/f,t2)]:
            assert isclose(calc,target,rel_tol=2e-8,abs_tol=1e-10),(r,calc,target)
        exact=width*envelope(lines)
        assert float(r['dust'])-1e-8 <= exact <= float(r['upper'])+1e-8
        assert abs(float(r['lower'])-max(0.,1-float(r['upper'])))<1e-8
        assert float(r['bg'])-float(r['lower'])<.008
    assert seen==len(patches)
    print(len(rows),'patch maps,',seen,'patches, both fluxes, both means, continuous-angle dual envelope OK')


if __name__=='__main__':
    test()
    test(True)
