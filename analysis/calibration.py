"""Steward flags, separate camera/slit runs, certified two-template residuals."""
import csv
from collections import defaultdict
from fractions import Fraction as Q
if __package__:
    from . import masking, tilt
else:
    import masking, tilt

DATA = masking.DATA
FOCUS = ('raw','both','shift_both')


def samples():
    groups = defaultdict(list)
    with (DATA/'standards.csv').open() as f:
        for r in csv.DictReader(f):
            if r['flag']:
                continue
            keys = ['clean',r['telescope'], 'run-'+r['run']+'-'+r['telescope']+'-'+r['aperture']]
            if int(r['cycle']) >= 3 and r['aperture']=='5' and Q(r['airmass'])<=Q(3,2):
                keys.append('slit')
            for key in keys:
                groups[key].append(int(r['idx']))
    return {key:ids for key,ids in groups.items() if len(ids)>=3}


def main():
    groups = samples()
    curves = {m:(c,w) for key,m,c,w in tilt.data_sets() if key=='all'}
    proof, report, triples = [], [], []
    for mask, sample, tab in masking.cases():
        if sample!='all':
            continue
        curve, radii = curves[mask]
        for key, ids in groups.items():
            if key not in ('clean','slit') and mask not in FOCUS:
                continue
            rows = {i:tab[i] for i in ids}

            def save(*record):
                proof.append((mask,key,*record))

            lo, bands = masking.lower(rows,save)
            hi = masking.upper(rows,save)
            assert 0<lo<hi
            slopes = [-1,2,5]
            bounds = {s:0 for s in slopes}
            for r in tilt.search(key,mask,{i:curve[i] for i in ids},radii):
                if r['drift'] in slopes and r['group']==1:
                    triples.append(r)
                    bounds[r['drift']] = r['lower']
            report.append((mask,key,len(ids),masking.pp(lo),masking.pp(hi),bands,*bounds.values()))
        print(mask,len(report),flush=True)
    for filename, header, values in (
        ('calibration','mask sample n lower upper bands centre drift2 drift5',report),
        ('calibration-proof','mask sample kind bands idx first second',proof),
        ('calibration-tilt',' '.join(triples[0]),[r.values() for r in triples])):
        with (DATA/(filename+'.csv')).open('w',newline='') as stream:
            writer = csv.writer(stream,lineterminator='\n')
            writer.writerow(header.split())
            writer.writerows(values)


if __name__=='__main__':
    main()
