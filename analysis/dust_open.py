"""Sensitivity to a clear polar line of sight. Same solver as dust_map.py."""
from dust_map import solve, save


def main():
    rows, sectors = [], []
    for mode in ('jav','adc','gap'):
        for angle in (5,10,20,30,45,60):
            row, patches = solve('Rakshit', mode, 1, 10, 64, angle)
            print(mode,angle,*(round(row[k],6) for k in ('dust','upper','cover')),flush=True)
            rows.append(row)
            sectors.extend(patches)
    save('-open',rows)
    save('-sectors',sectors)


if __name__=='__main__':
    main()
