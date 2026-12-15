"""Run the finite proper-time detector model (Python 3 and C++17)."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
FIELDS='direction profile A N i tau L R r x0 phi_over_A r_L r_R dR_dtau focus alternate iteration mass_error'.split()
CASES=[('single',x) for x in (0,.005,.01,.02,.04,.06,.065,.08,.1,.105)]+[
       (p,x) for x in (.01,.04) for p in ('same','flip')]


def save(name,fields,rows):
    with (ROOT/'data'/name).open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(fields)
        writer.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=4)
    parser.add_argument('--compiler',default='c++')
    args=parser.parse_args()
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'clocks'
        run([args.compiler,'-std=c++17','-O3','-Wall','-Wextra','-pedantic',
             ROOT/'analysis/clock_flow.cpp','-o',exe],check=True)
        def integrate(c):
            n,direction,profile,a=c
            output=check_output([exe,str(n),direction,str(a),profile],text=True)
            rows=list(csv.reader(output.splitlines()))
            if len(rows)!=257 or any(len(row)!=len(FIELDS) for row in rows):
                raise ValueError(c)
            return rows
        grid=[(n,d,p,a) for n in (256,512,1024,2048) for p,a in CASES for d in ('in','out')]
        latest={}
        summary=[]
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for (n,d,p,a),rows in zip(grid,pool.map(integrate,grid)):
                key=d,p,a
                def change(k):
                    if key not in latest:
                        return ''
                    return format(max(abs(float(row[k])-float(old[k]))
                                      for row,old in zip(rows,latest[key])),'.10g')
                phi=[float(r[10]) for r in rows]
                mean=sum((1 if i in (0,256) else 4 if i%2 else 2)*y
                         for i,y in enumerate(phi))/(3*256)
                summary.append([d,p,a,n,rows[0][9],rows[-1][9],format(mean,'.12g'),
                                format(max(map(abs,phi)),'.12g'),change(10),change(8),change(9),
                                *rows[0][-4:]])
                latest[key]=rows
        save('clock-tracks.csv',FIELDS,(r for rows in latest.values() for r in rows))
        save('clock-grids.csv','direction profile A N first_x last_x mean peak change_phi change_r change_x focus alternate iteration mass_error'.split(),summary)
        print(len(summary),'null grid runs and',len(latest),'final tracks of 257 readings each.')


if __name__=='__main__':
    main()
