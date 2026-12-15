"""Use each exterior's own clock. The model reads the resulting files offline."""
from bisect import bisect_left
import csv
import json
from math import erfc, fsum, prod, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STAMPS = [j/4 for j in range(73)]


def read(rows, channel, count=4):
    time = [row[6+channel] for row in rows]
    assert time[0] == 0 and time[-1] >= STAMPS[-1]
    assert all(t < s for t, s in zip(time, time[1:]))
    out = []
    for t in STAMPS:
        first = min(max(0, bisect_left(time, t)-count//2), len(rows)-count)
        indices = range(first, first+count)
        out.append(fsum(rows[i][4+channel] * prod((t-time[j])/(time[i]-time[j])
                        for j in indices if i != j) for i in indices))
    return out


def series(rows, count=4):
    channels = [read(rows, k, count) for k in (0, 1)]
    for i, t in enumerate(STAMPS):
        energy = [fsum(y*y for y in x[i:]) for x in channels]
        prob = [.5*erfc(-sqrt(s/2)/.05) for s in energy]
        yield [t, *(x[i] for x in channels), *energy, *prob]


def main():
    with (ROOT/'data/horizon-pair.csv').open(newline='') as file:
        reader = csv.reader(file)
        assert next(reader) == 'v h a_coh a_alt phi_coh phi_alt tau_coh tau_alt m_coh m_alt'.split()
        rows = [list(map(float, row)) for row in reader]
    assert len(rows) == 2049 and all(len(row) == 10 and row[0] == j/64
                                      for j, row in enumerate(rows))
    samples = list(series(rows))
    for name, trial in [('half density', series(rows[::2])), ('linear', series(rows, 2))]:
        errors = [[abs(x-y) for x,y in zip(a,b)] for a,b in zip(samples, trial)]
        print(name, 'max changes in phi, P', *(max(max(e[start:start+2]) for e in errors)
                                                 for start in (1,5)))
    with (ROOT/'data/horizon-readout.csv').open('w', newline='') as file:
        writer = csv.writer(file, lineterminator='\n')
        writer.writerow('tau phi_coh phi_alt S_coh S_alt P_coh_sigma05 P_alt_sigma05'.split())
        writer.writerows(samples)
    dataset = json.dumps(dict(rows=rows, samples=samples), separators=(',', ':'), allow_nan=False)
    (ROOT/'assets/readout-samples.js').write_text('window.horizonPair='+dataset+';\n', encoding='utf-8')


if __name__ == '__main__':
    main()
