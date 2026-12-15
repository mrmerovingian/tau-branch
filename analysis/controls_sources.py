"""Sky Patrol matched nearby stars. Default: verify bundled data, offline."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import json
from subprocess import run
from time import sleep
from io import BytesIO, StringIO
from gzip import GzipFile, decompress

DATA=Path(__file__).resolve().parents[1]/'data'
CONE='https://asassn-v3.ifa.hawaii.edu/v3/tess/cone?ra=187.277915&dec=2.052388&radius=600&limit=200'
TARGET='4021762621188215918'


def matched(cone):
    assert len(cone['sources'])==28 and not cone['truncated']
    src=cone['sources']
    assert src[0]['source_id']==TARGET
    return [src[0]]+[r for r in src[1:] if r['sep_arcsec']>=120 and
        abs(r['mags']['T_est']-src[0]['mags']['T_est'])<=1.5 and
        r['crowding']['contam_fraction']<=.2 and r['aperture_radius_pix']==1.5 and
        all(k in r['indexed_sectors'] for k in [46,91])]


def download(url,path):
    if path.exists():
        return
    p=run(['curl','-fsSL','--max-time','75',url],capture_output=True)
    if p.returncode:
        raise RuntimeError(p.stderr.decode())
    path.write_bytes(p.stdout)
    print(path.name,len(p.stdout),flush=True)
    sleep(2.1)


def fetch(folder):
    folder.mkdir(exist_ok=True)
    f=folder/'cone.json'
    download(CONE,f)
    cone=json.loads(f.read_text())
    print(cone['release_id'],len(matched(cone)))
    for r in matched(cone):
        key=r['source_id']
        url=('https://asassn-v3.ifa.hawaii.edu/v3/tess/sources/'+key+
             '/lc?sectors=46,91&quality=default&format=csv&release='+cone['release_id'])
        download(url,folder/(key+'.csv'))



RELEASE='tess-t472-b7df7b3e69fb'
STAR=DATA/'controls-stars.csv'
FLUX=DATA/'controls-flux.csv.gz'
CONE_FILE=DATA/'controls-cone.json'
FIELDS='idx source_id ra dec sep T G g r i contam n46 n91 bad46 bad91 sha256'


def target():
    with (DATA/'tess.csv').open() as f:
        return list(csv.DictReader(f))


def build(folder):
    cone=json.loads((folder/'cone.json').read_text())
    if cone['release_id']!=RELEASE:
        raise ValueError('different Sky Patrol release')
    ref=target()
    key={r['image_id']:j for j,r in enumerate(ref)}
    stars=[]
    series=StringIO()
    w=csv.writer(series,lineterminator='\n')
    w.writerow('idx j flux err bjd q'.split())
    for i,r in enumerate(matched(cone)):
        path=folder/(r['source_id']+'.csv')
        body=path.read_bytes()
        lines=body.decode().splitlines()
        assert '# release_id: '+RELEASE in lines and '# source_id: '+r['source_id'] in lines
        assert '# quality_mask_applied: 49335' in lines
        rows=list(csv.DictReader(s for s in lines if not s.startswith('#')))
        counts={46:0,91:0}
        assert len(set(a['image_id'] for a in rows))==len(rows)
        for item in rows:
            j=key[item['image_id']]
            counts[int(item['sector'])]+=1
            assert ref[j]['sector']==item['sector'] and item['valid']=='1'
            if not i:
                assert all(item[k]==ref[j][k] for k in ('bjd','quality','flux','flux_err'))
            w.writerow((i,j,item['flux'],item['flux_err'],item['bjd'],item['quality']))
        bad=[int(any(s.startswith('# unreadable_sectors: '+str(k)+' ') for s in lines)) for k in counts]
        assert all((n==0)==bool(b) for n,b in zip(counts.values(),bad))
        stars.append((i,r['source_id'],r['ra'],r['dec'],r['sep_arcsec'],
            *(r['mags'][k] for k in ('T_est','G','g','r','i')),r['crowding']['contam_fraction'],
            *counts.values(),*bad,sha256(b''.join(q for q in body.splitlines(keepends=True) if not q.startswith(b'#'))).hexdigest()))
    blob=BytesIO()
    with GzipFile(fileobj=blob,mode='wb',mtime=0) as out:
        out.write(series.getvalue().encode())
    star=StringIO()
    writer=csv.writer(star,lineterminator='\n')
    writer.writerow(FIELDS.split())
    writer.writerows(stars)
    if STAR.exists() and STAR.read_text()!=star.getvalue():
        raise ValueError('source revisions differ from the archived observations')
    FLUX.write_bytes(blob.getvalue())
    STAR.write_text(star.getvalue())
    CONE_FILE.write_bytes((folder/'cone.json').read_bytes())


def bundle():
    with STAR.open() as f:
        stars=list(csv.DictReader(f))
    assert [q['source_id'] for q in stars]==[r['source_id'] for r in matched(json.loads(CONE_FILE.read_text()))]
    rows=list(csv.DictReader(StringIO(decompress(FLUX.read_bytes()).decode())))
    assert len(rows)==sum(int(t[k]) for t in stars for k in ('n46','n91'))
    return stars,rows


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--source',type=Path)
    cli.add_argument('--fetch',action='store_true')
    args=cli.parse_args()
    if args.fetch:
        if not args.source:
            cli.error('set --source for downloads')
        fetch(args.source)
    if args.source:
        build(args.source)
    stars,rows=bundle()
    print(len(stars),'stars including the target,',len(rows),'photometric measurements.')
