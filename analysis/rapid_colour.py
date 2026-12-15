"""Colour sensitivity of the two g exposures on MJD 58237, 3C 273."""
import argparse
import csv
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from statistics import median
from subprocess import run

sys.dont_write_bytecode = True
if __package__:
    from . import night_plane
else:
    import night_plane

DATA = Path(__file__).resolve().parents[1]/'data'
EXTRA = '473201200005886'
GID = '473101200004287'
EVENT = ('48316910','48325116')
ROOT = 'https://irsa.ipac.caltech.edu/'
SOURCE = ROOT+'cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+187.2848956+2.0050852+0.00055&BANDNAME=r&FORMAT=CSV&COLLECTION=ztf_dr24'
FIELDS = ('g_oid r_oid mjd g_expid r_expid g r cg cr colour').split()


def read(path):
    with path.open() as src:
        return list(csv.DictReader(src))


def supplement(folder,fetch,meta,allowed):
    if not folder:
        for v in read(DATA/'rapid-colour.csv'):
            if v['r_oid']==EXTRA:
                yield dict(expid=v['r_expid'],oid=EXTRA,mag=v['r'])
        return
    files = {'extra.csv':SOURCE}
    for key in ['169109','251065']:
        files[key+'.fits'] = ROOT+f'ibe/data/ztf/products/sci/2018/0429/{key}/ztf_20180429{key}_000473_zg_c01_o_q2_psfcat.fits'
    for i,(file,url) in enumerate(files.items()):
        src = folder/('rapid-colour-'+file)
        if fetch and not src.exists():
            folder.mkdir(parents=True,exist_ok=True)
            run(['curl','-fsSL','--max-time','90','--output',str(src),url],check=True)
        if i:
            b = src.read_bytes()[:5760].decode('ascii')
            header = {b[j:j+8].strip():b[j+10:j+31].strip().strip("'").strip() for j in range(0,5760,80)}
            assert header['PCOLOR'].lower()=='g-r' and header['EXPID']==EVENT[i-1]
            assert abs(F(header['CLRCOEFF'])-F(meta[EVENT[i-1]]['clrcoeff']))<F(1,10**9)
    for r in read(folder/'rapid-colour-extra.csv'):
        if r['oid']==EXTRA and r['catflags']=='0' and r['expid'] in allowed:
            assert r['filtercode']=='zr' and r['field']=='473'
            assert math.hypot(float(r['ra'])-187.2848956,float(r['dec'])-2.0050852)<1/3600
            yield r


def observations(folder,fetch):
    target = read(DATA/'dense-observed.csv')
    refs = read(DATA/'rapid-controls.csv')
    meta = {r['expid']:r for r in target}
    stars = defaultdict(list)
    for r in refs+target:
        stars[r['oid']].append(r)
    allowed = {r['expid'] for r in refs if r['band']=='r'}
    stars[EXTRA] = list(supplement(folder,fetch,meta,allowed))
    def coords(k):
        if k==EXTRA:
            return 187.2848956,2.0050852
        return tuple(median(float(v[w]) for v in stars[k]) for w in ['ra','dec'])
    centres = {k:coords(k) for k in stars}
    for g in sorted(k for k,v in stars.items() if any(t['expid']==EVENT[0] for t in v)):
        x,y = centres[g]
        red, = [k for k,(a,b) in centres.items() if meta[stars[k][0]['expid']]['band']=='r'
                and math.hypot((x-a)*math.cos(math.radians(y)),y-b)<1/3600]
        by = defaultdict(dict)
        for k in [g,red]:
            for item in stars[k]:
                row = meta[item['expid']]
                day = int(F(row['mjd']))
                by[day].setdefault(k,[]).append((F(row['hjd']),item['expid'],item['mag']))
        for day,items in sorted(by.items()):
            if g not in items or red not in items or day==58237:
                continue
            _,a,b,mg,mr = min((abs(t-u),i,j,v,w) for t,i,v in items[g] for u,j,w in items[red])
            cg,cr = meta[a]['clrcoeff'],meta[b]['clrcoeff']
            colour = (F(mg)-F(mr))/(1-F(cg)+F(cr))
            yield dict(zip(FIELDS,map(str,[g,red,day,a,b,mg,mr,cg,cr,colour]),strict=True))


def estimates(records):
    by = defaultdict(list)
    for r in records:
        by[r['g_oid']].append((int(r['mjd']),F(r['colour'])))
    assert len(by)==12
    colours = {'none':{k:F(0) for k in by}}
    for mode in ['all_dates','near30']:
        colours[mode] = {k:median(v for d,v in group if mode=='all_dates' or abs(d-58237)<=30)
                         for k,group in by.items()}
    control = {k:v for k,v in colours['all_dates'].items() if k!=GID}
    print('C, 3C 273:',float(colours['all_dates'][GID]),'controls:',float(min(control.values())),
          float(max(control.values())), 'mean:',float(sum(control.values())/len(control)))
    coef = [F(r['clrcoeff']) for r in read(DATA/'dense-observed.csv') if r['expid'] in EVENT]
    results = {}
    for (day,band,sample),frames in night_plane.nights():
        if (day,band)!=(58237,'g'):
            continue
        assert tuple(frames)==EVENT
        entries,rows,_,base,_,_ = night_plane.design(frames)
        for mode,vals in colours.items():
            adjusted = [m+coef[EVENT.index(e)]*vals[k] for e,k,m in entries]
            p,_ = night_plane.fit(rows,adjusted,base)
            results[sample,mode] = p[-1]
            print(sample,mode,'%.10f'%float(p[-1]))
            if sample=='all':
                gap = sum((adjusted[j+12]-adjusted[j])*(1 if k==GID else F(-1,11))
                          for j,(_,k,_) in enumerate(entries[:12]))
                print('  relative to mean:',float(gap))
    return results


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path)
    cli.add_argument('--fetch',action='store_true')
    args=cli.parse_args()
    if args.fetch and not args.source:
        cli.error('Specify --source for external ZTF data')
    records=list(observations(args.source,args.fetch))
    out=DATA/'rapid-colour.csv'
    if out.exists():
        assert read(out)==records
    else:
        with out.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=FIELDS,lineterminator='\n')
            w.writeheader()
            w.writerows(records)
    estimates(records)
