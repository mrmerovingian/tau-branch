"""Recalculate 3C 273 night-by-night with four colour conventions.
Only the signed active sets are needed for the independent rational verifier.
"""
import csv
from fractions import Fraction as F
if __package__:
    from .night_plane import DATA, nights, design, fit
else:
    from night_plane import DATA, nights, design, fit

POLICIES = ('global','annual','repeat','ps1')


def inputs():
    with (DATA/'field-colour.csv').open() as f:
        values = {(int(r['mjd']),r['band'],r['oid']):r for r in csv.DictReader(f)}
    with (DATA/'dense-observed.csv').open() as f:
        coeff = {r['expid']:F(r['clrcoeff']) for r in csv.DictReader(f)}
    return values,coeff


def colour(row,policy):
    return F(row[policy] or row['global'] or row['ps1'])


def generate():
    values,coeff = inputs()
    for key,frames in nights():
        entries,vec,obs,base,_,_ = design(frames)
        for unit in ('mag','catalogue'):
            scale = [F(1) if unit=='mag' else F(frames[e][o]['magerr']) for e,o,_ in entries]
            scaled = [{j:x/z for j,x in row.items()} for z,row in zip(scale,vec)]
            for policy in POLICIES:
                adjusted = [(y+coeff[e]*colour(values[key[:2]+(o,)],policy))/z
                            for (e,o,y),z in zip(entries,scale)]
                p,_,active = fit(scaled,adjusted,base,return_basis=True)
                basis = ' '.join(str((i+1)*s) for i,s in active)
                yield (*key,unit,policy,float(p[-1]),p[-1],basis)


if __name__=='__main__':
    rows = list(generate())
    assert len(rows)==4464
    with (DATA/'palette.csv').open('w',newline='') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('mjd band sample unit policy radius exact basis'.split())
        out.writerows(rows)
    print('Certified',len(rows),'colour-dependent fits')
