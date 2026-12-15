"""Enclose delayed readings with an interval evolution and compare RK profiles."""
from csv import DictReader
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import readout_front as model
from quantum import Box, S, ONE, root
from vacuum import gate
from check_focusing import arm


def enclose(low, high, m, s_mid=False):
    # State E=Y/Z^6, V=Z³, q, p, I (upper envelope via Z ≤ 9/8). Uniform bounds for all b in [low,high] * 10^-12.
    mu = Box(1014*S, 1015*S)/1000
    b = Box(low*S, high*S)/10**12
    B2 = (b*(3*512**3)/mu.sq()).sq()*50
    bar = Box(99999*S, 100001*S)/100000
    def c(i, j):
        s = Box((18*m-j)*S, (18*m-i)*S)/(16*m)
        return Box((s-s*s.sq()/(6*512**2)).lo, s.hi)
    c0 = c(0, 0)
    state = (ONE, c0*c0.sq(), ONE, 0*ONE, 0*ONE)
    prev = 0*ONE
    margin = 100*S
    for i in range(2*m if s_mid else 5*m//2):
        nxt = gate(i+1, m)[0]
        W = Box(prev.lo, nxt.hi)
        dw = nxt-prev
        dw = Box(max(0, dw.lo), dw.hi)
        prev = nxt
        C = c(i, i+1)
        # Integral inclusion on every partial cell, using monotonicity of W.
        hull = tuple(x+Box(-k*S, k*S)/m for x,k in zip(state,(5,2,1,1,1)))
        E, V, q, p, I = hull
        assert E.lo > 0 and V.lo > 0
        dt = C.sq()/(16*m)/(root(E)*V)
        inc = (-2*B2*q.sq()*dw/(V.sq()), -3*bar*C.sq()/(16*m)/root(E),
               -p*dt, (W*q-3*bar*p)*dt, 9*dt/8)
        for x, d, h in zip(state, inc, hull):
            assert h.lo < x.lo+min(0,d.lo) and x.hi+max(0,d.hi) < h.hi
        state = tuple(x+d for x,d in zip(state,inc))
        if s_mid:
            if i+1 < 2*m:
                continue
            V, I, C = state[1], state[4], c(2*m,2*m)
        elif 2*i < 3*m:
            continue
        # Compare only the outermost sphere, all smaller ones then follow.
        d = 1-V/(C.sq()*C)
        delta = d/3+d.sq()/9
        assert d.lo > 0
        gap = delta*512*204/1000-13*ONE/16-I
        margin = min(margin, gap.lo)
    # Before the wave the comoving geodesic whose x=-7/32 is still in
    # the cap: I <= (9/8-Z)/.99999 < 11/32, since V decreases and Z > .8.
    assert state[1].lo*125 > S*64
    assert (9*ONE/8-4*ONE/5).hi*100000*32 < S*99999*11
    return margin, state[0].lo


def verify():
    r, R, h, H = arm(False)[600][:4]
    assert (h*h+r*r-R**6/300)*10**6 > 1014**2
    assert (H*H+R*R)*10**6 < 1015**2
    # T < .776 from sin(.176) > R/mu. Thus xi0 > .204.
    x = 176*ONE/1000
    assert (x-x.sq()*x/6).lo*1014 > R*1000*S
    x = 204*ONE/1000+30*ONE/(32*512)
    assert (x-x.sq()*x/6).lo > 204*S//1000
    for low, high, m, mid in [(162,165,9600,False),(165,200,3200,False),
                               (200,240,400,False),(240,280,400,False),
                               (133,135,9600,True),(135,162,4000,True)]:
        margin, E = enclose(low, high, m, mid)
        print(low,high,m,mid,margin/S,E/S)
        assert margin > 0
    T, mu = model.background()
    with (ROOT/'data/readout-front.csv').open() as f:
        rows = list(DictReader(f))
    assert len(rows)==101*len(model.VALUES)
    for pico in model.VALUES:
        current = [r for r in rows if int(r['pico'])==pico]
        assert len(current) == 101
        for row, values in zip(current, model.trace(pico, T, mu, m=800)):
            assert max(abs(float(row[k])-x) for k,x in zip(model.HEADER,values)) < 2e-8
            if not pico:
                assert abs(float(row['front'])-float(row['s'])+1) < 2e-11
            assert float(row['Y']) > 0
    print(len(rows),'rows, independent interval clock bounds and step refinement OK')


if __name__ == '__main__':
    verify()
