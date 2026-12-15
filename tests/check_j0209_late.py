"""Independent reaggregation of the 278 NEOWISE measurements, no network."""
import csv
from collections import Counter,defaultdict
from decimal import Decimal, getcontext
from hashlib import sha256
from math import isclose
from pathlib import Path
from statistics import median

DATA=Path(__file__).resolve().parents[1]/'data'
getcontext().prec=32


def read(name):
    with (DATA/('j0209-late'+name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def check(a,b):
    assert isclose(float(a),float(b),rel_tol=1e-11,abs_tol=1e-11),(a,b)


def main():
    raw=read('-frames')
    by_epoch=defaultdict(list)
    assert len(raw)==len({r['source_id'] for r in raw})==len({(r['scan_id'],r['frame_num']) for r in raw})==278
    source=''.join(','.join(list(r.values())[:-3])+'\n' for r in raw)
    assert sha256(source.encode()).hexdigest()=='06cad0d35300ac8221a3b4542358e8d6e36bb1822f207ed2989a7e730ad14ddd'
    for r in raw:
        t=float(r['mjd'])
        if not by_epoch or t-first>60:
            first=t
            epoch=len(by_epoch)+1
        by_epoch[epoch].append(r)
        assert int(r['epoch'])==epoch and int(r['late'])==(first>58847)
        assert r['cc_flags']=='0000' and r['nb']=='1' and r['na']=='0'
        assert float(r['saa_sep'])>5 and float(r['dist'])<1.19
    assert len(by_epoch)==22
    assert len([r for r in by_epoch[13] if float(r['mjd'])>58847])==2
    assert Counter(r['late'] for r in raw if int(r['keep']))=={'0':140,'1':104}
    assert max(float(r['mjd']) for r in raw if int(r['keep']))==60513.72679640
    stats=read('')
    sensitivity=read('-sensitivity')
    assert (len(stats),len(sensitivity))==(44,264)
    for q in stats+sensitivity:
        name=q.get('case','base')
        j=int(q['epoch'])
        b=q['band']
        subset=[]
        for r in by_epoch[j]:
            ok=r['moon_masked']=='00' and float(r['qual_frame'])*float(r['qi_fact'])>0
            if name!='broad':
                ok &= r['ph_qual'] in ('AA','AB','BA','BB')
            if name!='full' and j==13:
                ok &= float(r['mjd'])<=58847
            if name=='base':
                assert ok==bool(int(r['keep']))
            if name=='q10':
                ok &= r['qual_frame']=='10'
            if name=='near':
                ok &= float(r['dist'])<=1
            if name=='fit':
                ok &= all(float(r[band+'rchi2'])<2 for band in ('w1','w2'))
            if ok:
                subset.append(r)
        n=len(subset)
        assert int(q['n'])==n and n>=5
        assert int(q['late'])==(j>=14)
        check(q['mjd'],sum(Decimal(r['mjd']) for r in subset)/n)
        coef=Decimal(10).ln()/Decimal('2.5')
        zeropoint=Decimal(3631000)*(-coef*Decimal({'W1':'2.699','W2':'3.339'}[b])).exp()
        values=[zeropoint*(-coef*Decimal(r[b.lower()+'mpro'])).exp() for r in subset]
        avg=sum(values)/n
        check(q['flux'],median(values) if name=='median' else avg)
        if name=='base':
            stat=sum((f*Decimal(r[b.lower()+'sigmpro'])*coef)**2 for f,r in zip(values,subset)).sqrt()/n
            scatter=((sum(x*x for x in values)-n*avg**2)/(n*(n-1))).sqrt()
            check(q['stat'],stat)
            check(q['scatter'],scatter)
            check(q['err'],max(stat,scatter))
        else:
            base,=[r for r in stats if r['epoch']==str(j) and r['band']==b]
            check(q['diff'],float(q['flux'])-float(base['flux']))
    with (DATA/'echo-six-flux.csv').open() as f:
        old=[r for r in csv.DictReader(f) if r['id']=='1716222' and float(r['mjd'])>56000]
    matches=read('-overlap')
    assert len(matches)==len(old)==25
    for r in old:
        q,=[x for x in matches if x['band']==r['band'] and x['mandal_mjd']==r['mjd']]
        assert abs(float(q['mjd'])-float(r['mjd']))<1 and r['raw']==q['raw']
        check(q['diff'],float(q['flux'])-float(r['raw']))
    for name in ['base','q10','fit','near','broad','full','median']:
        for band in ('W1','W2'):
            pre,post=([float(r['flux']) for r in stats+sensitivity if r.get('case','base')==name
                       and r['band']==band and r['late']==late] for late in ('0','1'))
            assert len(pre)==13 and len(post)==9 and min(post)>median(pre)
    print('J0209: 278 exposures, 244 retained, 44 epoch fluxes, 264 variants, 25 matches checked.')


if __name__=='__main__':
    main()
