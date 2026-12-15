"""Optional high precision numerical audit. Requires mpmath 1.3.0.
This calculation uses the published decisions (lengths) and its own propagator.
It is a diagnostic and supplies no certified error bounds.
"""
import csv
from pathlib import Path
import mpmath as mp

mp.mp.dps = 85
one = mp.mpf(1)
zero = mp.mpf(0)
half = one/2
CASES = {'half': (half,one), 'early': (9*one/10,one), 'late': (2*one/5,one),
         'transition': (1/(1+mp.tan(1)),one), 'endpoint': (one/5,one),
         'weak': (half,half)}


def propagate(v, intervals):
    # Linear lift to [f, f', f², ff', f'², integral f²]. No trigonometric primitive.
    state = mp.matrix([1,v,1,v,v*v,0])
    for length, a in intervals:
        B = mp.zeros(6)
        B[0,1], B[1,0] = 1, -a
        B[2,3], B[3,2], B[3,4], B[4,3], B[5,2] = 2, -a, 1, -2*a, 1
        state = mp.expm(length*B)*state
    return state[0],state[1],state[5]


def run():
    count = 0
    rows = list(csv.DictReader((Path(__file__).parent/'certificates.csv').read_text().splitlines()))
    seen = set()
    for row in rows:
        name, n = row['case'], int(row['n'])
        seen.add((name,n))
        x, w = CASES[name]
        A, e = w*w, half**n
        v = e**4
        if name == 'transition' or w*mp.tan(w) < (1-x)/x:
            delta, power = one, 3
        else:
            # Equivalent tangency in angle variables, no sampled comparison function.
            root = lambda theta: theta+mp.cot(theta)-w/(1-x)
            delta = mp.findroot(root, (mp.mpf('1e-10'),w), solver='bisect',
                                tol=mp.mpf('1e-70'), maxsteps=260)/w
            power = 2
        if power != int(row['power']):
            raise ValueError('wrong regime')
        # Each trial halves an interval with initial endpoints e/2 and 2e.
        scale = 2**(n+1+int(row['iterations']))
        lo, hi = (mp.mpf(row['ell_'+key])*scale for key in ['lo','hi'])
        if mp.ceil(lo-mp.mpf('1e-55')) != mp.floor(hi+mp.mpf('1e-55')):
            raise ValueError('dyadic length is ambiguous')
        length = mp.nint((lo+hi)/2)/scale
        m, slope, I = propagate(zero, [(delta,A),(1-delta,zero)])
        c = ((1-delta)*(mp.cos(w*delta)**2 + m*mp.cos(w*delta)+m*m)/(6*A)
             if power == 2 else m*m/(3*A*A))
        intervals = [(delta-e,A),(e,zero)]
        y, p, area = propagate(v, intervals+[(length,A),(1-delta-length,zero)])
        b = 1/mp.sqrt(area+v)
        E = (e+length)*A
        D = 1/b**2-I
        L, R = e*A, length*A
        lower = v+(2*delta-delta**2)*m*m*v+m**4*((1-delta)*(L*L+R*R)/A+(L**3-R**3)/(3*A**2))
        values = dict(x=x,G=2*A,delta=delta,eps=e,ell=length,v=v,W1=m*p-slope*y,Q1=x*p+(1-x)*y,
                      I=I,b=b,gap=1/mp.sqrt(I)-b,J=area*b*b,K0=(1-area*b*b)/2,E=E,D=D,
                      lower_with_slack=lower,D_over_E2=D/E**2,c=c,ratio=D/(c*E**power))
        if power == 2:
            yy, pp, _ = propagate(v, intervals+[(2*e,A),(1-delta-2*e,zero)])
            values['rejected_Q1'] = x*pp+(1-x)*yy
        for key, value in values.items():
            low, high = (mp.mpf(row[key+'_'+k]) for k in ['lo','hi'])
            # Guard for independently rounded arithmetic on exact decimal endpoints.
            tol = mp.mpf('1e-50')
            if not low-tol <= value <= high+tol:
                raise ValueError((name,n,key,low,value,high))
            count += 1
    if len(rows)!=66 or seen!={(label,n) for label in CASES for n in range(6,17)}:
        raise ValueError('missing or duplicated sample')
    print(len(rows), 'rays,',count,'interval comparisons passed with matrix exponentials at',mp.mp.dps,'digits')


if __name__ == '__main__':
    run()
