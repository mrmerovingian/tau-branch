"""Two-template bounds for all ten masks of the Steward 3C 273 spectra."""
import csv
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

sys.dont_write_bytecode = True
if __package__:
    from . import colours, mixture
else:
    import colours, mixture

DATA = Path(__file__).resolve().parents[1] / 'data'
SCALE = 10**9  # integer units of 10^-9 percentage points


def cases():
    groups = [(key, list(group)) for key, group in colours.samples()]
    inputs = defaultdict(dict)
    with (DATA/'continuum.csv').open() as f:
        for r in csv.DictReader(f):
            idx = int(r['idx'])
            tab = inputs[r['mask']]
            assert idx not in tab
            tab[idx] = {j: F(r[f'I{j}']) for j in range(1, 6)}
    assert len(inputs) == 10
    for mask, tab in inputs.items():
        for sample, ids in groups:
            yield mask, sample, {i: tab[i] for i in ids}


def lower_units(rho):
    """Greatest integer s with ((100+s/S)/(100-s/S))² strictly below rho."""
    a, b = 0, 100*SCALE
    assert rho > 1
    while a+1 < b:
        mid = (a+b)//2
        if (100*SCALE+mid)**2*rho.denominator < (100*SCALE-mid)**2*rho.numerator:
            a = mid
        else:
            b = mid
    return a


def lower(rows, save):
    options = []
    for cols in combinations(range(1, 6), 3):
        bands = ''.join(map(str, cols))
        triples = []
        for k in cols:
            rho, _, _, _, t, _, _ = colours.solve(rows, cols, k)
            save('support', bands, k, str(t), str(rho))
            triples.append(rho)
        options.append((min(triples), bands))
    rho, bands = max(options)
    return lower_units(rho), bands


def upper(rows, save):
    _, templates, epochs = mixture.optimise(rows)

    def emit(kind, i, pair):
        a, b = map(str, pair)
        save(kind, '', i, a, b)
        return F(a), F(b)

    spectra = {i: emit('band', i, pair) for i, pair in enumerate(templates, 1)}
    weights = {i: emit('epoch', i, pair) for i, pair in epochs}
    assert set(weights) == set(rows) and all(min(x) >= 0 for x in [*spectra.values(), *weights.values()])
    error = max(abs((a*x+b*y)/rows[i][j] - 1) for i,(a,b) in weights.items()
                for j,(x,y) in spectra.items())
    return (100*SCALE*error).__floor__()+1


def pp(n):
    return f'{n//SCALE}.{n%SCALE:09d}'


def main():
    report, proof = [], []
    for mask, sample, rows in cases():
        def save(kind, bands, idx, first, second):
            proof.append((mask, sample, kind, bands, idx, first, second))

        low, bands = lower(rows, save)
        high = upper(rows, save)
        assert 0 < low < high < 100*SCALE
        record = (mask, sample, len(rows), pp(low), pp(high), bands)
        print(*record, flush=True)
        report.append(record)
    assert len(report) == 30
    for filename, header, values in (
            ('masking.csv', 'mask sample n lower upper bands', report),
            ('masking-proof.csv', 'mask sample kind bands idx first second', proof)):
        with (DATA/filename).open('w', newline='') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow(header.split())
            writer.writerows(values)


if __name__ == '__main__':
    main()
