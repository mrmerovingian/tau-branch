"""Maximum common variable fraction for a patchy, directly heated shell.
Needs scipy only to find witnesses. The verifier uses the standard library.
"""
from functools import lru_cache
from dust_radii import heat, radius, records, save


@lru_cache(None)
def components(origin, mix, step):
    src = next(x for x in records('dust-radii-source') if x['origin']==origin)
    row = next(x for x in records('dust-radii') if x['id']==src['id'])
    L = 10**float(src['logL'])
    z = float(row['z'])
    x1, x2 = (float(row[k])/float(src['relative']) for k in ('x1','x2'))
    ans = []
    for b in range(3 if mix else 1):
        for temp in range(400,1801,step):
            p, u, r, v = heat(z,temp,b)
            ans.append((b,temp,p/x1,r/x2,u,v,2*(1+z)*radius(L,temp,b)))
    return ans


def solve(origin, mode, mix, step, n, half_angle=0):
    from math import radians, cos
    width = cos(radians(half_angle))
    start = (1-width)/2
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    row = next(x for x in records('dust-radii') if x['id']=='1716222' and x['mode']==mode)
    t1,t2 = (float(row[k]) for k in ('t1','t2'))
    entries = components(origin,mix,step)
    _, _, a, b, u, v, w = np.array(entries).T
    size = len(a)
    angles = np.repeat(np.arange(n),size)
    delay = np.outer(start+width*(np.arange(n)+.5)/n,w).ravel()
    eq = np.stack([np.tile(a-b,n),np.tile(u,n)*(delay/t1-1),np.tile(v,n)*(delay/t2-1)])
    area = csr_matrix((np.ones(n*size),(angles,np.arange(n*size))),shape=(n,n*size))
    res = linprog(-np.tile(a,n),A_ub=area,b_ub=np.ones(n),A_eq=eq,b_eq=np.zeros(3),
                  method='highs-ds',options={'primal_feasibility_tolerance':1e-9,
                                           'dual_feasibility_tolerance':1e-9})
    assert res.success and abs(eq@res.x).max()<2e-6
    lam, m1, m2 = res.eqlin.marginals
    # At fixed temperature and index the expression is affine in cos(theta).
    # The integral of the envelope is bounded from above by trapezoids.
    slope = (m1*u/t1+m2*v/t2)*w
    const = a+lam*(a-b)-m1*u-m2*v
    fine = 2048
    h = np.maximum(0,(np.outer(np.linspace(start,1-start,fine+1),slope)+const).max(axis=1))
    upper = (h[0]/2+h[-1]/2+h[1:-1].sum())/fine*width
    f = -res.fun/n*width
    assert upper > f-1e-7
    tag = dict(origin=origin,mode=mode,mix=mix,step=step,n=n)
    if half_angle:
        tag["angle"]=half_angle
    row = dict(**tag,dust=f,upper=upper,bg=max(0.,1-f),lower=max(0.,1-upper),
               lam=lam,h1=m1,h2=m2,cover=width*res.x.sum()/n/max(1,f))
    patches=[]
    for j in np.where(res.x>0)[0]:
        beta,T = entries[j%size][:2]
        patches.append(dict(**tag,i=int(j//size),beta=beta,T=T,share=res.x[j]/max(1,f)))
    return row,patches


def main():
    results,examples = [],[]
    for origin in ('Mandal','Rakshit'):
        for mode in ('adc','jav','gap'):
            for mix in (0,1):
                for step,n in ((25,64),(10,128)):
                    row,patches=solve(origin,mode,mix,step,n)
                    results.append(row)
                    examples.extend(patches)
                    if n==128:
                        print(origin,mode,mix,*(round(row[k],6) for k in ('lower','bg','cover')))
    save('-map',results)
    save('-patches',examples)


if __name__=='__main__':
    main()
