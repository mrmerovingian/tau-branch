"""Check the published six-object extract and ICCF scans independently in microdays."""
import csv
from collections import Counter,defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import median

import numpy as np

DATA=Path(__file__).resolve().parents[1]/'data'
DAY=10**6


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def series(seq,key):
    t=np.array([int(Decimal(r['mjd'])*DAY) for r in seq],dtype=np.int64)
    assert np.all(np.diff(t)>0)
    return t,np.array([int(Decimal(r[key])*10000) for r in seq])


def side(nodes,points,offset):
    t,f=nodes
    u,g=points
    at=u+offset[:,None]*DAY
    j=np.searchsorted(t,at,side='right').clip(1,len(t)-1)
    width=t[j]-t[j-1]
    h=at-t[j-1]
    # Barycentric interpolation. All products are exact int64 before division.
    x=(f[j-1]*(width-h)+f[j]*h)/width
    width[(h==0)|(h==width)]=0
    width[(at<t[0])|(at>t[-1])]=10**14
    return x,g,width


def corr(a,cap):
    x,y,width=a
    mask=width<=cap*DAY
    n=mask.sum(axis=1)
    # Raw moment formula recentered about fixed origins for numerical conditioning.
    u=(x-y.mean())*mask
    v=(y-y.mean())*mask
    su=u.sum(axis=1)
    sv=v.sum(axis=1)
    xx=n*np.einsum('ij,ij->i',u,u)-su*su
    yy=n*np.einsum('ij,ij->i',v,v)-sv*sv
    xy=n*np.einsum('ij,ij->i',u,v)-su*sv
    valid=(n>=6)&(xx>1e-8)&(yy>1e-8)
    r=np.full(len(n),np.nan)
    r[valid]=xy[valid]/np.sqrt(xx[valid]*yy[valid])
    return r,n


def check(x,y):
    if not np.isfinite(y):
        assert x=='',x
    else:
        assert abs(float(x)-y)<2e-7,(x,y)


def verify_peak(r,lags,row):
    if not np.any(r>0):
        assert row['peak']==row['cent']==row['r']==''
        return
    pos=np.nanargmax(r)
    check(row['peak'],lags[pos])
    check(row['r'],r[pos])
    idx=np.flatnonzero(r>=.8*r[pos])
    block,=[p for p in np.split(idx,np.flatnonzero(np.diff(idx)>1)+1) if pos in p]
    check(row['cent'],np.dot(r[block],lags[block])/r[block].sum())


def main():
    optical,infrared,objects,table=map(read,('echo-optical','echo-six-flux','echo-sample','echo-sample-lag'))
    summary,profile,drops=map(read,('echo-optical-iccf','echo-optical-profile','echo-optical-drop'))
    assert (len(optical),len(summary),len(profile),len(drops))==(1011,96,6174,181)
    assert all(float(r['err'])>0 and r['survey'] for r in optical)
    counts=Counter(r['id'] for r in optical)
    assert counts==dict(zip('2578827 1561676 1716222 36047 1413956 1666630'.split(),[378,145,79,161,155,93]))
    within=Counter()
    signs=defaultdict(dict)
    for uid in counts:
        source,=[r for r in objects if r['id']==uid]
        o=series([r for r in optical if r['id']==uid],'flux')
        assert len(o[0])==int(source['nopt'])
        check(source['opt'],median(o[1])/10000)
        for key,t in [('mjd0',o[0][0]),('mjd1',o[0][-1])]:
            check(source[key],t/DAY)
        span=o[0][-1]-o[0][0]
        lags=np.arange(-(span//(5*DAY)),span//(2*DAY)+1)
        for band in ('W1','W2'):
            rows=[r for r in infrared if r['id']==uid and r['band']==band]
            stats,=[r for r in table if r['id']==uid and r['band']==band]
            saved=[r for r in profile if r['id']==uid and r['band']==band]
            assert [int(r['lag']) for r in saved]==list(lags[lags%10==0])
            for mode in ('raw','adc'):
                for paired in (False,True):
                    v=series([r for r in rows if not paired or int(r['visit'])],mode)
                    left,right=side(o,v,-lags),side(v,o,lags)
                    for case,cap in ([('matched',10000)] if paired else [('base',10000),('year',365),('half',183)]):
                        row,=[r for r in summary if (r['id'],r['band'],r['mode'],r['case'])==(uid,band,mode,case)]
                        assert row['lag']==stats[mode]
                        j=np.searchsorted(lags,int(row['lag']))
                        a,na=corr(left,cap)
                        b,nb=corr(right,cap)
                        r=.5*(a+b)
                        for key,expected in [('nir',na[j]),('nopt',nb[j]),('ir',a[j]),('opt',b[j]),('at',r[j])]:
                            check(row[key],expected)
                        verify_peak(r,lags,row)
                        if mode=='adc':
                            for datum,value in zip(saved,r[lags%10==0]):
                                check(datum[case],value)
                        if row['cent']:
                            inside=-int(stats[mode+'_minus'])<=float(row['cent'])-int(row['lag'])<=int(stats[mode+'_plus'])
                            within[mode,case]+=int(inside)
            for i,hit in enumerate(rows):
                row,=[r for r in drops if (r['id'],r['band'],r['mjd'])==(uid,band,hit['mjd'])]
                assert row['visit']==hit['visit']
                v=series(rows[:i]+rows[i+1:],'adc')
                at=np.array([int(row['peak']),int(stats['adc'])])
                probe=lags if hit['visit']=='1' or uid=='1716222' else at
                r=(corr(side(o,v,-probe),10000)[0]+corr(side(v,o,probe),10000)[0])/2
                if probe is lags:
                    verify_peak(r,lags,row)
                    r=r[np.searchsorted(lags,at)]
                check(row['r'],r[0])
                check(row['at'],r[1])
                if row['visit']!='0':
                    signs[uid,row['visit']][band]=float(row['cent'])
    assert [within['adc',s] for s in ('base','matched','year','half')]==[12,12,11,5]
    assert len(signs)==88 and [k for k,v in signs.items() if v['W2']<=v['W1']]==[('36047','1')]
    print('ICCF: 1011 optical fluxes, 96 summaries, 6174 profiles, 181 omission diagnostics checked.')


if __name__=='__main__':
    main()
