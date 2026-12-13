"""Independent finite-state checks of the occupation and phase bounds."""
import csv
import math
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
import codes

IDX = range(3)


def matrix(fn):
    return [[fn(i, j) for j in IDX] for i in IDX]


def helstrom(a, b):
    # A traceless Hermitian 3x3 matrix has half trace norm = spectral radius.
    d = matrix(lambda i, j: a[i][j] - b[i][j])
    assert abs(sum(d[i][i] for i in IDX)) < 2e-14
    scale = math.sqrt(sum(abs(x)**2 for row in d for x in row)/6)
    if scale == 0:
        return 0.5
    det = sum(d[0][j] * (d[1][j-2]*d[2][j-1] - d[1][j-1]*d[2][j-2])
              for j in IDX).real
    angle = math.acos(max(-1., min(1., det/(2*scale**3)))) / 3
    return 0.5 + scale * max(abs(math.cos(angle + i*2*math.pi/3)) for i in IDX)


def loss(rho, eta):
    # Beam splitter in the basis |0>, |1>, |2>, tracing out the lost quanta.
    def elem(i, j):
        return sum(math.sqrt(math.comb(i+k, k)*math.comb(j+k, k))
                   * eta**((i+j)/2) * (1-eta)**k * rho[i+k][j+k]
                   for k in range(3-max(i, j)))
    return matrix(elem)


def population(rho):
    return (rho[1][1] + 2*rho[2][2]).real


def random_state(rng):
    def amplitude():
        return complex(rng.gauss(0, 1), rng.gauss(0, 1))
    basis = [[amplitude(), amplitude()*rng.random(), amplitude()*rng.random()**2]
             for _ in range(3)]
    norm = sum(abs(x)**2 for vec in basis for x in vec)
    return matrix(lambda i, j: sum(v[i]*v[j].conjugate() for v in basis)/norm)


def mixed_tests():
    rng = random.Random(1403)
    for _ in range(1000):
        a, b = random_state(rng), random_state(rng)
        eta = rng.random()
        na, nb = population(a), population(b)
        bounds = codes.limits((na+nb)/2, eta)
        x, y = loss(a, eta), loss(b, eta)
        assert math.isclose(population(x), eta*na, rel_tol=2e-14)
        assert helstrom(x, y) <= min(helstrom(a, b), bounds["upper"]) + 1e-12
        twirled = [matrix(lambda i, j: r[i][j] if i == j else 0) for r in (x, y)]
        assert helstrom(*twirled) <= bounds["number_mean"] + 1e-12
        cap = codes.limits(max(na, nb), eta)["number_equal"]
        assert helstrom(*twirled) <= cap + 1e-12


def code_tests(n, eta):
    c = codes.examples(n, eta)
    for field, visibility in (("phase", 1.), ("phase_half", .5)):
        off = visibility * math.sqrt(n*(1-n)) * 1j
        pair = [loss([[1-n, s*off, 0], [-s*off, n, 0], [0, 0, 0]], eta)
                for s in (-1, 1)]
        assert abs(helstrom(*pair) - c[field]) < 1e-13
    # Independent vacuum environments for the two one-particle modes.
    pair = []
    for mode in (1, 2):
        rho = matrix(lambda i, j: 0.)
        rho[0][0] = 1-n + n*(1-eta)
        rho[mode][mode] = n*eta
        pair.append(rho)
    assert abs(helstrom(*pair) - c["dual"]) < 1e-13
    assert max(c.values()) <= codes.limits(n, eta)["upper"] + 1e-14


def check():
    params = codes.parameters()
    assert abs(params["profile"][1]-57.1065195322) < 1e-9
    assert abs(params["pulse"][0]-1.0324678e-11) < 1e-18
    # Integrate overlap of two unit balls at separation x independently.
    overlap = lambda x: (4+x)*(2-x)**2/16
    inv = (2/math.pi)*(overlap(0)+4*overlap(1)+overlap(2))/3
    assert math.isclose(1/inv, params["ball"][1])
    assert .96464 < codes.examples(params["ball"][0], 1.)["phase"] < .96465
    assert abs(codes.examples(codes.PHASE95, 1.)["phase"]-.95) < 1e-14
    assert abs(codes.examples(codes.DUAL95, 1.)["dual"]-.95) < 1e-14
    bound = Fraction(str(codes.WINDOW))
    assert bound*(1-bound) < Fraction(".31746")**2
    with (codes.DATA/"window-bound.csv").open(encoding="utf8") as source:
        assert all(Fraction(row[5]) < bound for row in list(csv.reader(source))[1:])
    with (codes.DATA/"codes.csv").open(encoding="utf8") as archive:
        saved = list(csv.DictReader(archive))
    assert len(saved) == 808
    for row, expected in zip(saved, codes.rows(), strict=True):
        assert row["case"] == expected["case"]
        for field in row.keys() - {"case"}:
            if expected.get(field) is None:
                assert row[field] == ""
            else:
                assert math.isclose(float(row[field]), expected[field], rel_tol=1e-14)
    for n in (0., .1, .5, .7, 1., params["ball"][0], params["profile"][0]):
        for eta in (0., .01, .5, .95, 1.):
            code_tests(n, eta)
    mixed_tests()
    print("Проверены 808 строк, 35 пар параметров и 1000 пар смешанных состояний.")


if __name__ == "__main__":
    check()
