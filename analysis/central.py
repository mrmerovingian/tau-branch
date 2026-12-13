"""Joint scalar-collapse calculations. Python 3.10+, C++17, no external libraries."""
import csv
import math
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from transit import ROOT, save, interp

def cases():
    base=dict(sign=1,amp=1e-6,dose=.1,cut=.59,mode=0,div=4,edge=.4,mask=.06)
    for n in (400,800,1600,2400):
        for name,mods in [('main',{}),('strong',dict(amp=1e-4))]:
            yield dict(case=name,N=n,**(base|mods))
    for name,mods in [
        ('negative',dict(sign=-1)),('blank',dict(sign=0)),('zero_dose',dict(dose=0)),
        ('passive',dict(amp=0)),('background',dict(amp=0,dose=0,sign=0)),
        ('bright',dict(dose=.24)),('slow',dict(mode=1)),('common',dict(mode=2)),
        ('common_neg',dict(mode=2,sign=-1)),('wide_mask',dict(mask=.1)),
        ('late',dict(cut=.6)),('early',dict(cut=.58)),('wide',dict(edge=.2)),
        ('null',dict(mode=3)),('near',dict(cut=.599,dose=.24)),
        ('null_coarse',dict(mode=3)),('half',dict(div=8)),('train_common',dict(mode=2))]:
        yield dict(case=name,N=800 if name in ('null_coarse','half','train_common') else 1600,**(base|mods))

def path(tmp,c):
    return tmp/(c['case']+str(c['N'])+'.csv')

def simulate(tmp):
    exe=tmp/'central'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-Wextra',
                    ROOT/'analysis/central.cpp','-o',exe],check=True)
    def launch(c):
        with path(tmp,c).open('w') as f:
            subprocess.run([exe,*map(str,list(c.values())[1:])],stdout=f,check=True)
        print(c['case'],c['N'],flush=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(launch,cases()))

def read(tmp,c):
    with path(tmp,c).open() as stream:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
def crossing(rows,key,target,after=-.1):
    for i in range(1,len(rows)):
        a,b=rows[i-1],rows[i]
        if a['eta']>=after and a[key]<=target<=b[key] and b[key]>a[key]:
            return a['eta']+(target-a[key])*(b['eta']-a['eta'])/(b[key]-a[key])
    raise ValueError(key)

def shape(z):
    if abs(z)>=1:return 0.,0.
    t=1/(1-z*z)
    f=math.exp(1-t)
    return -2*z*t*t*f,(-2*t*t-8*z*z*t**3+4*z*z*t**4)*f

D=4*math.pi/3

def project(rows,c):
    # Single linear receiver on the stellar surface. No tag or sign in its total score.
    # Integrate the proper-time derivative by parts using a smooth compact window.
    series=[r for r in rows if .96-1e-10<=r['eta']<=1.04+1e-10]
    assert len(series)%2
    score=tag=norm=0.
    for i,r in enumerate(series):
        e=r['eta'];z=(e-1)/.04
        h,dh=shape(z)
        w=4 if i%2 else 2
        y=r['psiS'];s=r['As'];f=y/s
        bg=(1+2.25*2.13*r['t']**2)**(1/3)
        j=r['feedback']
        if c['mode']==2 and .98<e<1:j-=200*math.sin(math.pi*(e-.98)/.02)**4
        # Invert the nonsingular relation between derivatives of R*chi and r*phi.
        B=1-D*(c['amp']*f)**2
        x=math.sqrt(D)*c['amp']*f
        u=math.atanh(x)*f/x if x else f
        a=.5*bg*(s*r['hs']+r['Gs'])
        drive=a*f+math.sqrt(B)*(j-a*u*math.sqrt(B))/(1-D*c['amp']**2*f*u)
        score+=w*(-dh*y-.04*h*drive)
        tag+=w*(-dh*r['tagS'])
        norm+=w*h*h
    return score/norm,tag/norm

def accumulate(rows,c):
    # Outgoing tangent in the Einstein frame. Normalize dt/dlambda_J=1 at eta=0.
    t0=None
    ln_p=sf=dust=medium=0.
    for r in rows:
        if r['eta']<0 or r['a_mid']>1:continue
        t=r['t'];radius=r['r_mid'];l=r['l_mid'];A=r['A_mid']
        B=1-D*(c['amp']*r['phi_mid'])**2
        q=(r['Z_mid']+2.13*(1-2/A**3))/r['G_mid']
        if t0 is not None:ln_p-=.5*(l+prev_l)*(t-t0)
        p=math.exp(ln_p)
        field=p*(c['amp']*r['in_mid'])**2/B**3
        matter=3*q*p/(8*math.pi*r['L_mid']*A*A*B*B)
        v=r['V_mid']
        w=c['dose']*8/.24*math.sin(math.pi*(1.60-v)/.08)**4 if 1.52<v<1.60 else 0.
        rad=w*p*(r['Vdot']/(radius*B))**2/math.pi if w else 0.
        if t0 is not None:
            sf+=.5*(prev_sf+field)*(t-t0)
            dust+=.5*(prev_dust+rad)*(t-t0)
            medium+=.5*(prev_m+matter)*(t-t0)
        t0,prev_l,prev_sf,prev_dust,prev_m=t,l,field,rad,matter
        r.update(field=sf,dust=dust,medium=medium,flux=field+rad,p=p)

def summarize(c,rows):
    cut=next(i for i,r in enumerate(rows) if r['stop'])
    early=rows[:cut+1];late=rows[cut+1:];edge=rows[cut]
    def mx(key,selected=rows):
        return max(abs(r[key]) for r in selected)
    def at(t):
        return min(rows,key=lambda r:abs(r['eta']-t))
    score,tag=project(rows,c)
    at0=at(0);read=at(.77)
    surface=at(1.)
    t_cross=crossing(rows,'expS',0,.51)
    Vcross=interp(rows,t_cross,'Vs')
    entry=crossing(rows,'V_mid',edge['Vs'],.55)
    encounter=crossing(rows,'V_mid',Vcross,.55)
    crossingS=crossing(rows,'a_mid',1,.8)
    end_time=crossing(rows,'a_right',.77,.70)
    final=next(r for r in rows[::-1] if 'field' in r)
    packet=[r for r in rows if .96<=r['eta']<=1.04]
    return dict(**c,source_clock=edge['source'],b_cut=edge['b'],v_cut=edge['Vs'],
        t_bounce=crossing(rows,'h0',0),t_center=crossing(rows,'a_mid',0),
        center_pi=at0['pi0'],center_A=at0['A0'],t_surface_root=t_cross,v_root=Vcross,
        eta_cut_ray=entry,eta_root_ray=encounter,a_root_ray=interp(rows,encounter,'a_mid'),
        t_edge=crossing(rows,'a_left',1,.8),t_exit=crossingS,t_last=crossing(rows,'a_right',1,.8),
        t77end=end_time,margin77=edge['Vs']-interp(rows,end_time,'V3'),
        y40=at(.4)['Y4'],central40=at(.4)['T4'],y77=read['Y3'],central77=read['T3'],
        y_surface=surface['psiS'],central_surface=surface['tagS'],peak=max(abs(r['psiS']) for r in packet),
        out_score=score,tag_score=tag,residual=score-tag,
        scalar_total=final['field'],dust_total=final['dust'],matter_total=final['medium'],
        scalar_cut=at(entry)['field'],dust_cut=at(entry)['dust'],
        scalar_U=at(encounter)['field'],dust_U=at(encounter)['dust'],
        m_cut=edge['mass'],m_end=rows[-1]['mass'],mass_err=mx('mass_balance',early),
        mass_err2=mx('mass_balance',late),null_err=mx('edgeErr',late),
        match_pre=mx('interface',early),match_post=mx('interface',late),
        max_cR=mx('cR'),max_ch=mx('ch'),max_cK=mx('cK'),max_cf=mx('cf'),
        min_L=min(r['minL'] for r in rows),min_G=min(r['minG'] for r in rows),
        min_B=min(r['minB'] for r in rows),max_feedback=mx('feedback',early))

def analyze(tmp):
    summary=[];tracks=[];signals=[]
    for c in cases():
        rows=read(tmp,c)
        accumulate(rows,c)
        s=summarize(c,rows)
        summary.append(s)
        print(c['case'],c['N'],*(format(s[k],'.8g') for k in
            ('out_score','tag_score','residual','t_exit','margin77','scalar_total','dust_total','mass_err','mass_err2')),flush=True)
        if c['N']!=1600 or c['case'] not in ('main','strong','zero_dose','bright','common','late','near','negative','common_neg','slow'):
            continue
        for r in rows:
            if r['eta']>=0 and abs(200*r['eta']-round(200*r['eta']))<1e-7 and 'field' in r:
                tracks.append(dict(case=c['case'],**{k:r[k] for k in ('eta','a_mid','r_mid','V_mid','plus','minus','tag_mid','field','dust','medium','flux','p')}))
            if .94<=r['eta']<=1.06 and abs(1600*r['eta']-round(1600*r['eta']))<1e-7:
                signals.append(dict(case=c['case'],eta=r['eta'],total=r['psiS'],tag=r['tagS'],
                   other=r['psiS']-r['tagS'],As=r['As'],hs=r['hs'],Gs=r['Gs']))
    save('central.csv',summary)
    save('central-path.csv',tracks)
    save('central-wave.csv',signals)

if __name__=='__main__':
    with tempfile.TemporaryDirectory(prefix='tau-path-') as folder:
        simulate(Path(folder))
        analyze(Path(folder))
