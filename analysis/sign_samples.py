"""Generate the local sign model samples from both numerical tables."""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    # Embedded samples also work offline over file://.
    samples = {}
    for file in ('sign-flow', 'sign-profiles'):
        with (ROOT / 'data' / (file+'.csv')).open(encoding='utf-8') as f:
            for r in csv.DictReader(f):
                if int(r['N']) == 2048:
                    key = r['direction'], float(r['A']), r.get('profile','single'), float(r['label'])
                    if key in samples:
                        raise ValueError(key)
                    samples[key] = round(float(r['psi_over_A']), 9)
    readings = {d:[[samples[d,.04,p,j/160] for p in ('same','flip')] for j in range(-20,21)]
                for d in ('in','out')}
    readings['single'] = [[a, samples['in',a,'single',3/16], samples['out',a,'single',3/16]]
                          for a in (0,.005,.01,.02,.04,.06,.08)]
    (ROOT/'assets/sign-samples.js').write_text(
        '// Generated from data/sign-flow.csv and data/sign-profiles.csv\nwindow.signSamples='
        + json.dumps(readings, separators=(',',':'), allow_nan=False) + ';\n', encoding='utf-8')


if __name__ == '__main__':
    main()
