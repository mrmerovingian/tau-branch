"""Reproduce data/sign-flow.csv, using only a C++17 compiler and Python 3."""
import argparse
import concurrent.futures
import csv
from pathlib import Path
import subprocess
import tempfile


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--output', type=Path, default=root / 'data/sign-flow.csv')
    parser.add_argument('--compiler', default='c++')
    parser.add_argument('--profiles', type=Path, default=root / 'data/sign-profiles.csv')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'sign_flow'
        subprocess.run([args.compiler, '-std=c++17', '-O3', '-Wall', '-Wextra', '-pedantic',
                        root / 'analysis/sign_flow.cpp', '-o', exe], check=True)
        grid = [(n, a, d) for n in (256, 512, 1024, 2048)
                for a in ('0', '0.005', '0.01', '0.02', '0.04', '0.06', '0.08')
                for d in ('out', 'in')]

        profiles = [(n, '0.04', d, str(s/160), profile)
                    for n in (1024, 2048) for s in range(-20, 21)
                    for d in ('out', 'in') for profile in ('same', 'flip')]

        def run(case):
            line = subprocess.check_output([exe, *map(str, case)], text=True)
            return next(csv.reader([line.strip()])) + list(case[4:])

        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            rows = list(pool.map(run, grid))
            pairs = list(pool.map(run, profiles))
        with args.output.open('w', newline='') as out:
            writer = csv.writer(out, lineterminator='\n')
            writer.writerow('direction A N label q V psi_over_A w qL qR M_far E_max alternate_max iteration_max'.split())
            writer.writerows(rows)
        with args.profiles.open('w', newline='') as out:
            writer = csv.writer(out, lineterminator='\n')
            writer.writerow('direction A N label q V psi_over_A w qL qR M_far E_max alternate_max iteration_max profile'.split())
            writer.writerows(pairs)
        print(len(rows), 'single and', len(pairs), 'double pulse runs')


if __name__ == '__main__':
    main()
