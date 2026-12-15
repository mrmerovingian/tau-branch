"""Collect common-time diagnostics of the ingoing spherical strip, C++17."""
import csv
import io
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AMPS = (1e-10, 2e-10, 1e-7, 2e-7, 3e-7, 5e-7, 1e-6, 2e-6)
CASES = [(a, m, 3, 1) for a in AMPS for m in (64, 128)]
CASES += [(a, 256, 3, 1) for a in (1e-10, 1e-7, 2e-7, 1e-6, 2e-6)]
CASES += [(1e-6, 128, 3, 2), (1e-6, 128, 6, 1), (-1e-6, 128, 3, 1)]


def run(path, case):
    a, m, pad, ref = case
    p = subprocess.run([str(path), str(m), str(a), '.60', str(pad), str(ref)],
                       text=True, check=True, capture_output=True)
    print(p.stderr.strip(), 'pad', pad, 'ref', ref, flush=True)
    rows = [{k: float(v) for k, v in x.items()} for x in csv.DictReader(io.StringIO(p.stdout))][::ref]
    assert len(rows) == 1761 and all(abs(x['eta']+.20-i/2200) < 1e-11 for i, x in enumerate(rows))
    # Compare the same 1761 epochs. The C++ console also monitors between these epochs.
    summary = dict(amp=a, m=m, pad=pad, ref=ref)
    for key in ('D', 'minT', 'minR', 'speed', 'speed29', 'fast', 'back', 'edge', 'maxP', 'perr', 're', 'te', 'we', 'qe'):
        summary[key] = (min if key in ('D', 'minT', 'minR') else max)(x[key] for x in rows)
    summary.update(etaPeak=max(rows, key=lambda x: x['fast'])['eta'],
                   chi=rows[-1]['chi'], chi29=rows[-1]['chi29'])
    return summary, rows


def dump(name, rows):
    with (ROOT/'data'/f'{name}.csv').open('w', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td)/'beam'
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3', '-ffp-contract=fast',
                        str(ROOT/'analysis/raycone.cpp'), '-o', str(exe)], check=True)
        with ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(lambda c: run(exe, c), CASES))
    by_case = {k: rows for k, (_, rows) in zip(CASES, results)}
    trace = []
    for (a, m, pad, ref), (info, rows) in zip(CASES, results):
        other = by_case[abs(a), 128, 3, 1]
        for k in ('fast', 'chi', 'chi29', 'minT', 'minR'):
            info['diff_'+k] = max(abs(x[k]-y[k]) for x, y in zip(rows, other))
        if m == 128 and a > 0 and pad == 3 and ref == 1:
            for x in rows[::4]:
                trace.append(dict(amp=a, **{k: x[k] for k in (
                    'eta', 'chi', 'u', 'minus', 'plus', 'cr2', 'ct2', 'speed', 'fast',
                    'minT', 'minR', 'chi29', 'speed29', 'back')}))
    dump('raycone-grid', [x for x, _ in results])
    dump('raycone', trace)


if __name__ == '__main__':
    main()
