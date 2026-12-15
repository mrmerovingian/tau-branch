"""Build offline chart data from the 0.46 tables, without rounding calculations."""
import csv
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
SETS={
    'sharing':['sharing','sharing-limits','sharing-front','packet-access','outer-read',
               'lineage-erasure','lineage-erasure-cost'],
    'blends':['peers-image','peers-image-grid','peers-image-fit','peers-image-omit',
              'peers-image-inject','peers-mix-curves','peers-mix-limits']
}


def convert(k,x):
    if x=='':
        return None
    if k in ('id','band','at','shape','param'):
        return x
    return int(x) if x.lstrip('-').isdigit() else float(x)


def render(base):
    d={}
    for name in SETS[base]:
        with (ROOT/'data'/(name+'.csv')).open() as f:
            d[name]=[{k:convert(k,v) for k,v in row.items() if k not in ('witness','weights')}
                     for row in csv.DictReader(f)]
    return 'window.'+base+'Data='+json.dumps(d,separators=(',',':'),allow_nan=False)+';\n'


if __name__=='__main__':
    for name in SETS:
        (ROOT/'assets'/(name+'-data.js')).write_text(render(name))
