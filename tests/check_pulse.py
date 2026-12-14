"""Independent geometric and physical checks of the matched calculation."""
from pathlib import Path
import csv
import sys
from math import isclose
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'analysis'))
from pulse import launch,initial,MASS
from branch import bg,potential,K
from certify_pulse import certify,causal


def read(name):
    with (root/'data'/(name+'.csv')).open() as stream:
        return [{k:float(v) if k not in ('quantity','side') else v for k,v in r.items()}
                for r in csv.DictReader(stream)]


def check():
    causal()
    cert=certify()
    for row in read('pulse-bounds'):
        assert abs(row['bound']-float(cert[row['quantity']]))<1.01e-18
    station=read('station')[-1]
    assert station['delta_M']==MASS and station['v']==.001
    runs=read('pulse')
    assert len(runs)==12
    residuals=[]
    mixing=[]
    for run,(key,rows) in zip(runs,launch(),strict=True):
        bit,n,mass,mix=key
        assert key==(run['bit'],run['n'],run['mass'],run['noise'])
        last=rows[-1]
        if not mass:
            assert max(abs(r['L']-bg(r['t'])) for r in rows)<1e-10
            assert all(r['G']==r['deficit']==r['delta_C']==0 for r in rows)
            continue
        if mass==MASS:
            assert abs(last['A']-station['R'])<2e-10
            assert abs(last['P']-station['U'])<2e-10
            assert abs(last['w']-station['W'])<2e-10
            assert isclose(last['deficit'],station['Gamma_loss'],rel_tol=2e-5)
        if mix==.5:mixing.append(rows)
        assert abs(last['K']-K-2*mass)<5e-15
        assert abs(potential(last['A'])-2*mass/last['A']-
                   ((1-last['deficit'])**2-last['P']**2))<5e-14
        assert 2.85<last['J']/last['deficit']<3.1
        for i,r in enumerate(rows):
            assert .84<r['w']<2.4 and r['L']>.99 and r['deficit']>=0
            assert abs(r['K']-K)<2e-6 and 0<=r['delta_C']<1e-6
            assert 0<=r['transmitted']<=1+1e-14
            assert max(map(abs,sum(initial(r),())))<1e-4
            if .034<=r['a']<=.036:
                f=mix if bit else 1-mix
                assert abs(r['transmitted']-f)<1e-12
                assert (mass/MASS)*f*2.49e-11<=r['deficit'] and (f or r['deficit']==0)
        # Independent compatibility check along the last ingoing ray.
        if mass==MASS and bit==0 and not mix:
            peak=0
            for i in range(1,len(rows)-1):
                p,r,q=rows[i-1:i+2]
                a=r['a']
                if abs(a-.05)<1e-8:continue
                derivative=lambda k:(q[k]-p[k])/(q['a']-p['a'])
                b=1-r['deficit']-a*r['P']
                assert abs(derivative('t')+r['L'])<2e-6
                assert abs((q['a']*q['A']-p['a']*p['A'])/(q['a']-p['a'])-b*r['L'])<8e-6
                if .022<a<.028:
                    peak=max(peak,abs(derivative('delta_C')-r['G']))
            residuals.append(peak)
        # Check angular curvature using the spatial Gauss equation.
        active=min(rows,key=lambda r:abs(r['a']-.035))
        assert isclose(run['deficit'],active['deficit'],rel_tol=1e-10)
        d=active['deficit']
        tang=d*(2-d)/(.035*bg(3.77))**2
        assert isclose(run['signal'],tang,rel_tol=1e-6)
    assert all(l[k]==r[k] for l,r in zip(*mixing,strict=True) for k in l if k!='bit')
    assert residuals[2]<.35*residuals[1]<.35**2*residuals[0]
    for row in runs:
        assert (row['rho_min_radius']<0)==bool(row['mass'])
        if row['mass']==MASS and row['noise']<=.2:
            assert (row['signal']*1e9>1.30 if row['bit']==0 else row['signal']*1e9<.60)
    for p in read('pulse-meter'):
        assert p['kappa_tan']==0 if p['bit']==1 else 1.67e-9<p['kappa_tan']<2.83e-9
    print('OK: Vaidya matching, exact recovery without radiation, constraints,',
          'equal-mixture control, readout, density. G residuals:',residuals)


if __name__=='__main__':
    check()
