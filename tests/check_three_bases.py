"""Independent finite arithmetic for the three-Pauli-basis loss bound."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, cos, pi, sin, sqrt
from random import Random


def weights(n):
    return [F(comb(n, k)*4**k, 5**n) for k in range(n+1)]


def thresholds():
    for n in range(1, 10):
        p = weights(n)
        assert sum(p) == 1
        # Maximum even allowing arbitrary, non-monotonic sector distances.
        gap = sum(max(a-b, 0) for a, b in zip(p, reversed(p)))
        assert gap == max(sum((p[k]-p[n-k])*d[k] for k in range(n+1))
                          for d in product((0, 1), repeat=n+1))
        majority = sum(p[n//2+1:]) + (p[n//2]/2 if n % 2 == 0 else 0)
        assert 1-gap == 2*(1-majority)
        if n <= 8:
            assert 1-gap >= F('0.066688') > 3*F('0.02')
        if n in (7, 8):
            assert majority == F(15104, 15625)
    assert majority == F(382976, 390625)
    assert (1+majority)/2 == F('0.99020928')
    assert 1-majority/2 == F('0.50979072')
    decoupling = 3 * (2*F('.51') - 1) / 2
    overlap = (1-decoupling)**2
    assert decoupling == F('.03') and overlap == F('.9409')
    assert (2*overlap+1)/3 == F('.9606')
    assert F('.92') * majority > F('.90')
    assert F('.92') * (1-majority) < F('.02')
    assert F('.92') + F('.08')/4 == F('.94') < overlap
    # With a hidden share the five-particle obstruction uses just one axis.
    # D_R - 4 D_E <= sum positive parts of the sector coefficient differences.
    for n in range(1, 6):
        p = weights(n)
        slope = 4
        intercept = sum(max(a-slope*b,0) for a,b in zip(p, reversed(p)))
        assert intercept <= F('.7104')
        assert F('.90') > intercept + slope*F('.02')
    p = weights(6)
    assert (1+sum(p[4:]))/2 == F('.95056')
    assert (1+sum(p[:3]))/2 == F('.50848')
    assert (1+sum(p[:4]))/2 == F('.54944')


def rank(rows, prime):
    if not rows:
        return 0
    a = [list(row) for row in rows]
    pivots = 0
    for j in range(len(rows[0])):
        pos = next((i for i in range(pivots, len(rows)) if a[i][j] % prime), None)
        if pos is None:
            continue
        a[pos], a[pivots] = a[pivots], a[pos]
        inv = pow(a[pivots][j], -1, prime)
        for i in range(pivots+1, len(rows)):
            c = a[i][j]*inv % prime
            a[i] = [(x-c*y) % prime for x, y in zip(a[i], a[pivots])]
        pivots += 1
    return pivots


def subsets(n, degree, prime):
    # Full column rank on retained shares excludes all off-diagonal terms
    # on the complement. Full row rank on lost shares makes them uniform.
    count = 0
    for k in range(n+1):
        for subset in combinations(range(1, n+1), k):
            rows = [[pow(i, j, prime) for j in range(1, degree+1)] for i in subset]
            assert rank(rows, prime) == min(k, degree)
            assert rank([[1]+r for r in rows], prime) == min(k, degree+1)
            count += 1
    return count


def middle():
    # Build the cross term of the partial trace from all 343 codewords per bit.
    words = [[tuple((b + c*x + d*x*x + e*x**3) % 7 for x in range(1, 7))
              for c,d,e in product(range(7), repeat=3)] for b in (0, 1)]
    for group in combinations(range(6), 3):
        rest = sorted(set(range(6)) - set(group))
        def table(ws):
            return {tuple(w[i] for i in group): tuple(w[i] for i in rest) for w in ws}
        a, b = map(table, words)
        assert len(a) == len(b) == len(set(a.values())) == len(set(b.values())) == 343
        permutation = {a[u]: b[u] for u in a}
        jumps = {tuple((v-j) % 7 for j, v in zip(u, t)) for u, t in permutation.items()}
        assert len(jumps) == 1 and (0,0,0) not in jumps
        unseen = set(permutation)
        cycles = 0
        while unseen:
            start = current = next(iter(unseen))
            for _ in range(7):
                unseen.remove(current)
                current = permutation[current]
            assert current == start
            cycles += 1
        assert cycles == 49
    p = weights(6)
    assert sum(p[4:]) == F('.90112') and sum(p[:3]) == F('.01696')
    assert p[3] == F('.08192')
    for fn in (cos, sin):
        d3 = sum(abs(fn(2*pi*j/7)) for j in range(7))/7
        external = (1 + float(sum(p[:3])) + float(p[3])*d3)/2
        assert external > .53
        if fn is cos:
            assert abs(d3 - .641994172490705) < 2e-15
            assert abs(external - .5347760813052194) < 2e-15


def cross_check():
    """General two-qubit bipartitions, independent of the loss channel."""
    rng = Random(4603)

    def vector():
        return [complex(rng.gauss(0,1), rng.gauss(0,1)) for _ in range(4)]

    def inner(a, b):
        return sum(x.conjugate()*y for x,y in zip(a,b))

    def unit(x):
        norm = sqrt(inner(x,x).real)
        return [v/norm for v in x]

    def partial(a,b):
        return [sum(a[2*i+j]*b[2*k+j].conjugate() for j in (0,1))
                for i,k in product((0,1), repeat=2)]

    def swap(a):
        return [a[0],a[2],a[1],a[3]]

    def det(a):
        return a[0]*a[3]-a[1]*a[2]

    def norm1(a):
        return sqrt(inner(a,a).real + 2*abs(det(a)))

    def distance(a,b):
        return norm1([x-y for x,y in zip(partial(a,a), partial(b,b))])/2

    def check_pauli(a):
        pauli = [(1,0,0,1), (0,1,1,0), (0,-1j,1j,0), (1,0,0,-1)]
        coeff = []
        for p in pauli:
            matrix = [sum(a[2*i+j]*a[2*k+l].conjugate()*p[2*l+j]
                          for j,l in product((0,1), repeat=2))
                      for i,k in product((0,1), repeat=2)]
            assert norm1(matrix) < 1+1e-13
            coeff.append(matrix)
        for i,j,k,l in product((0,1), repeat=4):
            rebuilt = sum(x[2*i+k]*p[2*j+l] for x,p in zip(coeff,pauli))/2
            assert abs(rebuilt-a[2*i+j]*a[2*k+l].conjugate()) < 1e-14

    for _ in range(128):
        u = unit(vector())
        check_pauli(u)
        v = vector()
        overlap = inner(u,v)
        v = unit([b-overlap*a for a,b in zip(u,v)])
        r, s = partial(u,u), partial(v,v)
        fid2 = inner(r,s).real + 2*sqrt(abs(det(r)*det(s)))
        c = norm1(partial(swap(u),swap(v)))
        assert abs(c*c-fid2) < 3e-14
        assert 1-distance(u,v) <= c+1e-14
        def mode(phase):
            return swap([(a+phase*b)/sqrt(2) for a,b in zip(u,v)])
        assert c <= distance(mode(1),mode(-1))+distance(mode(1j),mode(-1j))+1e-14


if __name__ == "__main__":
    thresholds()
    assert subsets(6,3,7) + subsets(7,3,11) + subsets(9,4,11) == 704
    middle()
    cross_check()
    print("N=1..9, 704 subsets, 20 balanced splits, 128 isometries and Pauli expansions, recovery bounds OK")
