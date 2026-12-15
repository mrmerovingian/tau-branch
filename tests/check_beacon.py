"""Check all triplet bounds with integers and all phase cells with bit sets."""
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_night_plane import measurements,read

PERIODS = (60,75,90,120,180,240,300,450,600,900,1200,1800,2700,3600,5400,
           7200,10800,14400,21600,43200,86400)
PARTIAL_GAPS = {(86400,0):F('19516.98888384'),(86400,1):F('19520.98888384'),
                (86400,5):F('19536.98888384'),(90,5):F('6.61092352')}


def pair_bounds(positions,changes,q,sigma):
    # Affine model: the four augmented coordinate rows have a left null vector
    # given by signed 3x3 minors.  Normalise its quasar coefficient to +1.
    ids = [i for i in changes if i!=q]
    unit = lcm(*(f.denominator for o in changes for f in positions[o]))
    xy = {o:tuple(int(z*unit) for z in positions[o][1:]) for o in changes}
    def minor(i,j,k):
        x,y = xy[i]
        a,b = xy[j]
        u,v = xy[k]
        return (a-x)*(v-y)-(b-y)*(u-x)
    scale = lcm(sigma.denominator,*(d.denominator for d in changes.values()))
    err = int(sigma*scale)
    y = {i:int(d*scale) for i,d in changes.items()}
    minors = {(i,j):minor(q,i,j) for i,j in combinations(ids,2)}
    lo = hi = None
    trials = 0
    for i,j,k in combinations(ids,3):
        d = minor(i,j,k)
        if not d:
            continue
        a,b,c = -minors[j,k],minors[i,k],-minors[i,j]
        assert a+b+c+d==0
        dev = (a*y[i]+b*y[j]+c*y[k]+d*y[q])*(1 if d>0 else -1)
        den = abs(d)
        total = err*(den+abs(a)+abs(b)+abs(c))
        if hi is None or (total+dev)*hi[1]<hi[0]*den:
            hi = total+dev,den
        if lo is None or (total-dev)*lo[1]<lo[0]*den:
            lo = total-dev,den
        trials += 1
    assert hi[0]>0 and lo[0]>0 and trials
    return F(hi[0],hi[1]*scale),F(lo[0],lo[1]*scale),trials


def check_pairs():
    meta = {r['expid']:r for r in read('dense-observed')}
    colours = {(r['mjd'],r['band'],r['oid']):F(r['ps1'] or r['global']) for r in read('field-colour')}
    saved = {}
    for r in read('beacon-pairs'):
        key = r['first'],r['second'],r['band']
        assert key not in saved
        saved[key] = F(r['plus']),F(r['minus'])
    results = []
    count = 0
    for (day,band,sample,unit),frames,positions,observed in measurements():
        if sample!='all' or unit!='mag':
            continue
        q = meta[frames[0]]['oid']
        for e,f in combinations(frames,2):
            assert F(meta[e]['hjd'])<F(meta[f]['hjd'])
            dc = F(meta[f]['clrcoeff'])-F(meta[e]['clrcoeff'])
            s = F('0.032' if band=='g' else '0.058')+abs(dc)/10
            dm = {o:observed[f,o][0]-observed[e,o][0]+dc*colours[day,band,o] for o in positions
                  if (e,o) in observed and (f,o) in observed}
            plus,minus,n = pair_bounds(positions,dm,q,s)
            assert saved.pop((e,f,band))==(plus,minus),(e,f)
            results.append((e,f,plus,minus))
            count += n
    used = {e for a,b,_,_ in results for e in (a,b)}
    assert len(results)==632 and not saved and len(used)==696
    assert all(F(meta[e]['exptime'])==30 for e in used)
    clock = {e:(F(meta[e]['hjd'])-2458000)*86400 for e in used}
    return results,clock,count


def phase_check(row,pairs,clock,rank):
    period,jitter = int(row['period']),int(row['jitter'])
    tick = lcm(*(t.denominator for t in clock.values()),2)
    P,h = period*tick,(15+jitter)*tick
    t = {e:int(time*tick)%P for e,time in clock.items()}
    cuts = {0,P}
    for x in t.values():
        cuts.update((x+d)%P for d in (h,-h,P//2+h,P//2-h))
    edges = sorted(cuts)
    pos = {v:i for i,v in enumerate(edges)}
    n = len(edges)-1
    assert n==int(row['cells'])
    all_bits = (1<<n)-1
    # Bit j represents the whole open cell (edges[j],edges[j+1]).
    def arc(left,right):
        if left>=right:
            return 0
        a,b = pos[left%P],pos[right%P]
        middle = abs((1<<a)-(1<<b))
        return middle if a<b else all_bits^middle
    bright = {e:arc(x-P//2+h,x-h) for e,x in t.items()}
    dark = {e:arc(x+h,x+P//2-h) for e,x in t.items()}
    bits = [0]*len(pairs).bit_length()
    hits = []
    for a,b,_,_ in pairs:
        plus,minus = bright[a]&dark[b],dark[a]&bright[b]
        assert not plus&minus
        hits.extend((plus,minus))
        # Simultaneously increment every selected cell's binary counter.
        carry = plus|minus
        j = 0
        while carry:
            bits[j],carry = bits[j]^carry,bits[j]&carry
            j += 1
    smallest = all_bits
    minpairs = 0
    for j in reversed(range(len(bits))):
        if smallest&~bits[j]:
            smallest &= ~bits[j]
        else:
            minpairs |= 1<<j
    assert minpairs==int(row['minpairs'])
    # Threshold feasibility: the first level covering all phases is optimal.
    remaining,answer = all_bits,None
    for bound,indices in rank:
        previous = remaining
        for i in indices:
            remaining &= ~hits[i]
        if not remaining:
            answer = bound
            break
    assert remaining.bit_count()==int(row['empty'])
    length = F(sum(edges[j+1]-edges[j] for j in range(n) if remaining>>j&1),tick)
    expected = period if period<=4*(15+jitter) else PARTIAL_GAPS.get((period,jitter),0)
    assert length==expected
    if answer is None:
        assert minpairs==0 and row['upper']==''
        valid = remaining
    else:
        val = F(row['upper'])
        assert minpairs>0 and val-F(1,10**8)<answer<=val and (val*10**8).denominator==1
        valid = previous
    i = (valid&-valid).bit_length()-1
    phase = F(edges[i]+edges[i+1],2*tick)
    assert float(phase)==float(row['phase'])
    # Direct scalar evaluation of the reported witness, including its sign.
    def state(e):
        u = (clock[e]-phase)%period
        if u%(F(period,2))<15+jitter or u%F(period,2)>F(period,2)-15-jitter:
            return 0
        return 1 if u<F(period,2) else -1
    state_at = {e:state(e) for e in clock}
    direct = [plus if state_at[a]==1 else minus for a,b,plus,minus in pairs
              if state_at[a]*state_at[b]==-1]
    assert min(direct,default=None)==answer
    return n


def day_shadow(repeated):
    """Check gaps that hide the entire bright half, including exposures with no pair."""
    P,p,k = 86400,10800,20
    rows = list(read('dense-observed'))
    assert all(F(r['exptime'])==30 for r in rows)
    full = {r['expid']:(F(r['hjd'])-2458000)*P for r in rows}
    assert len(full)==1190 and len(repeated)==696
    assert all(full[e]==t for e,t in repeated.items())
    for obs,last,left,margin,width in [
        (repeated,'104555483','4417.24563488','6382.75436512','9688.49444192'),
        (full,'253356916','5851.62811712','4948.37188288','8254.11195968')]:
        # Rotate so that the proposed bright interval [0,P/2) cannot wrap.
        q = {e:(t-p)%P for e,t in obs.items()}
        assert min(q,key=q.get)=='192315768' and max(q,key=q.get)==last
        assert all(P//2<=t-k and t+k<=P for t in q.values())
        assert P-max(q.values())-k==F(margin)
        assert min(q.values())-k-P//2==F('3305.7400768')
        # Enumerate every arc between successive frame centres on the phase circle.
        points = sorted(t%P for t in obs.values())
        windows = [(a+k,b-k-P//2) for a,b in zip(points,points[1:]+[points[0]+P])
                   if b-a>=P//2+2*k]
        assert windows==[(F(left),F('14105.7400768'))]
        assert windows[0][1]-windows[0][0]==F(width)


def main():
    pairs,clock,trials = check_pairs()
    day_shadow(clock)
    levels = defaultdict(list)
    for i,(_,_,a,b) in enumerate(pairs):
        levels[a].append(2*i)
        levels[b].append(2*i+1)
    rank = sorted(levels.items())
    need = {(p,j) for p in PERIODS for j in (0,1,5)}
    cells = 0
    for r in read('beacon'):
        need.remove((int(r['period']),int(r['jitter'])))
        cells += phase_check(r,pairs,clock,rank)
    assert not need
    print('OK:',trials,'triplets, 632 pairs, 63 period and jitter settings,',cells,'phase cells.')


if __name__=='__main__':
    main()
