"""Candidate energy brackets for binary opposite shifts of one oscillator.
The separate integer verifier uses no numerical eigensolver or scipy.
"""
from csv import DictWriter
from math import exp, isqrt, factorial, log, sqrt, asin
from pathlib import Path
import numpy as np
from scipy.special import eval_genlaguerre,gammaln
from scipy.linalg import eigh
from scipy.optimize import brentq

DATA=Path(__file__).resolve().parents[1]/'data'


def cosine(t,D):
    M=np.zeros((D,D))
    for i in range(D):
        m=2*i
        n=np.arange(i,D)*2
        M[i,i:]=np.exp((gammaln(m+1)-gammaln(n+1)-t*t)/2+(n-m)*log(t))*eval_genlaguerre(m,n-m,t*t)
    return M+np.triu(M,1).T


def bracket(t,p,D):
    delta=2*p-1
    c=sqrt(1-delta**2)
    a=asin(delta)/(sqrt(2)*t)
    angle=max(0.,a-1/(2*a))**2/2
    z=0. if c==0 else min(1.,t*t/(-2*log(c)))
    gaussian='' if not z else (1-z)**2/(4*z)
    vacuum=(1+sqrt(1-exp(-t*t)))/2
    row=dict(t=t,p=p,angle=angle,gaussian=gaussian,vacuum=vacuum,signal=t*t/4)
    if exp(-t*t/2)<=c:
        return dict(**row,lo=0,hi=0,eta=0,D=0),[]
    C=cosine(t,D)
    n=np.arange(D)*2
    N=np.diag(n)
    def ground(eta):
        _,y=eigh(N+eta*C,subset_by_index=[0,0])
        y=y[:,0]
        return float(y@C@y),y*np.sign(y[0])
    def solve(z):
        return brentq(lambda a:ground(a)[0]-z,0.,100.,xtol=1.e-13)
    eta=round(solve(c),10)
    assert eta<2*D
    # A trial above and a trial below the exact overlap. Their span contains
    # a feasible real even vector, including at p=1.
    trials=[]
    for z in [c+1e-8,c-1e-8]:
        _,y=ground(solve(z))
        def coeff(v,k):
            F=factorial(2*k)
            return round(float(v)*1e15*(isqrt(F)/sqrt(F)))
        trials.append([coeff(v,k) for k,v in enumerate(y)])
    y=ground(eta)[1]
    value=(n*y)@y
    margin=.00001 if t>=.75 else .0001
    return dict(**row,lo=max(0.,round(value-margin,8)),hi=round(value+.000001,8),eta=eta,D=D),trials


def save(name,entries):
    with (DATA/(name+'.csv')).open('w',newline='') as fp:
        out=DictWriter(fp,entries[0].keys(),lineterminator='\n')
        out.writeheader()
        out.writerows(entries)


if __name__=='__main__':
    table=[]
    cert=[]
    for t in [.5,.625,.75,.875,1.,1.125,1.25,1.375,1.5,1.625,1.75,1.875,2.]:
        for p in [.95,.99,1.]:
            D=64 if t<=.625 else 40
            r,vectors=bracket(t,p,D)
            table.append(r)
            if vectors:
                for j,(a,b) in enumerate(zip(*vectors)):
                    cert.append(dict(t=t,p=p,j=j,a=a,b=b))
            if t in (.5,1.,2.):
                print(t,p,r['lo'],r['hi'],r['eta'],r['gaussian'])
    save('shift-energy',table)
    save('shift-witness',cert)
