"""Проверка вероятностей и дерева сайта. Запуск через Python 3 и Node.js."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from math import comb, isclose
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]


def population(k, p, n):
    """Точное распределение Z_n через переходы из каждого возможного Z_(n-1)."""
    law = [Fraction(0), Fraction(1)]
    for _ in range(n):
        updated = [Fraction(0) for _ in range((len(law)-1)*k+1)]
        for size, weight in enumerate(law):
            slots = k * size
            for births in range(slots+1):
                updated[births] += (weight * comb(slots, births) *
                                    p**births * (1-p)**(slots-births))
        law = updated
    assert sum(law) == 1
    assert sum(j*w for j, w in enumerate(law)) == (k*p)**n
    return 1-law[0]


def reference(k, value, depths):
    """Считаем через вероятность исчезновения, включая её наименьший корень."""
    with localcontext() as ctx:
        ctx.prec = 90
        p = Decimal.from_float(value)
        extinction = Decimal(0)
        result = []
        for i in range(max(depths)+1):
            if i in depths:
                result.append(float(1-extinction))
            extinction = (1-p+p*extinction)**k
        if p == 1:
            return result, 1.
        if k*p <= 1:
            return result, 0.
        low, high = Decimal(0), Decimal(1)
        for _ in range(200):
            q = (low+high)/2
            if (1-p+p*q)**k > q:
                low = q
            else:
                high = q
        return result, float(1-(low+high)/2)


def website(pairs, depths, samples):
    js = """
    const {survival,limit,tree}=require('./assets/generations.js');
    const [pairs,depths,samples]=JSON.parse(require('node:fs').readFileSync(0,'utf8'));
    const rows=pairs.map(([k,p])=>[depths.map(n=>survival(k,p,n)),limit(k,p)]);
    const trees=samples.map(args=>tree(...args));
    process.stdout.write(JSON.stringify([rows,trees]));
    """
    result = subprocess.run(['node', '-e', js], input=json.dumps([pairs, depths, samples]),
                            text=True, capture_output=True, check=True, cwd=ROOT)
    return json.loads(result.stdout)


def check():
    depths = [0, 1, 2, 3, 5, 10, 40, 200, 1000]
    pairs = [(k, p) for k in range(1, 5) for p in sorted({
        *[i/100 for i in range(101)], 1/k, 1/k-1e-8, min(1., 1/k+1e-8), 1e-10, 1-1e-10
    })]
    samples = [(k, p, n, seed) for k in range(1, 5) for seed in (1, 57, 502)
               for p in (0., .25, .5, .75, 1.) for n in (0, 3, 5)]
    rows, trees = website(pairs, depths, samples)
    assert len(pairs) == len(rows) and len(samples) == len(trees)
    for (k, p), (survival, limit) in zip(pairs, rows):
        predicted, infinite = reference(k, p, depths)
        assert isclose(limit, infinite, rel_tol=1e-8, abs_tol=2e-15), (k, p, limit, infinite)
        assert all(0 <= s <= 1 for s in [*survival, limit])
        assert all(a+1e-13 >= b for a, b in zip(survival, survival[1:]+[limit]))
        assert len(depths) == len(survival) == len(predicted)
        for n, s, expected in zip(depths, survival, predicted):
            assert isclose(s, expected, rel_tol=1e-11, abs_tol=1e-70), (k, p, n, s, expected)
            if n <= 3 and p in (0., .25, .5, .6, .75, 1.):
                exact = population(k, Fraction(str(p)), n)
                assert isclose(s, float(exact), rel_tol=1e-13)
        if k == 2 and p == .6:
            assert isclose(limit, 5/9) and isclose(survival[depths.index(10)], .5794648799885672)

    histories = {}
    for (k, p, n, seed), tree in zip(samples, trees):
        ids = {node['id'] for node in tree}
        assert len(ids) == len(tree) and '' in ids
        for node in tree:
            key = node['id']
            assert node['level'] == len(key) <= n
            assert all(d in '1234'[:k] for d in key)
            assert node['parent'] == (key[:-1] if key else None)
            if key:
                assert key[:-1] in ids
        if p == 0:
            assert ids == {''}
        if p == 1:
            assert Counter(map(len, ids)) == {j: k**j for j in range(n+1)}
        if n:
            previous = 3 if n == 5 else 0
            assert {key for key in ids if len(key) <= previous} == histories[k,p,previous,seed]
        if p:
            assert histories[k,p-.25,n,seed] <= ids
        histories[k,p,n,seed] = ids
    print(f'Проверено {len(rows)} пар параметров, {len(depths)} глубин и {len(trees)} деревьев.')


if __name__ == '__main__':
    check()
