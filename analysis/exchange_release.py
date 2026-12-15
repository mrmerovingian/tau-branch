"""Build supplement 25 with the local models and analytical dependencies."""
from clock_release import ROOT, checked, save
from sensing_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-24.md'] = data.pop('README.md')
    for key in (
        'notes/exchange.md', 'notes/cosmic-record.md', 'notes/return-cost.md', 'notes/equal-tail.md', 'notes/exchange.ru.html',
        'analysis/exchange.py', 'analysis/sign_html.js', 'tests/check_exchange.py', 'tests/check_exchange_null.py',
        'assets/exchange.js', 'data/exchange.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        earlier = 'sensing'+suffix
        lines = (ROOT/earlier).read_text(encoding='utf-8').splitlines()
        i = next(j for j,line in enumerate(lines) if 'id="revision71"' in line)
        old = 'Случай равенства открыт.' if suffix == '.ru.html' else 'Equality remains open.'
        anchor = lines[i].split('<a id="revision71"')[0]+old+'</p>'
        assert data[earlier].decode().count(anchor) == 1
        data[earlier] = data[earlier].decode().replace(anchor, lines[i]).encode()
        key = 'exchange'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = '\n'.join(line for line in page.split('\n') if 'id="revision72"' not in line)
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/exchange.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'exchange'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/exchange.ru.html#return-cost-3"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Запись в поле · дополнение 25

[English model](exchange.html) · [Дополнение 24](README-24.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Запись в поле · 0.72

[Модель](exchange.ru.html) · [Доказательства](notes/exchange.ru.html) · [Взаимодействие](notes/exchange.md) · [Цена поворота](notes/return-cost.md) · [Порог](notes/equal-tail.md) · [Формулы](tests/check_exchange.py) · [Численный контроль](tests/check_exchange_null.py) · [CSV](data/exchange.csv)

При сферическом коллапсе с положительной космологической постоянной построено точное решение с тремя полями. Одно из них изначально равно нулю на всём срезе и получает знак другого. У двух знаков одинаковый тензор энергии-импульса. Для чтения нужны заданный нуль и чувствительность к знаку.

[Космологический след](notes/cosmic-record.md) объединяет две задачи. В одном решении появляется захваченная сфера, а передний край волны оставляет запись в расширяющейся внешней области. Для выбранного наблюдателя она сохраняется неограниченно долго. Без требования симметрии условие (B6) ограничивает предельные состояния нескольких полей одной связной компонентой критического множества в компактном диапазоне. Для изолированных состояний остаётся одно. При постоянном потенциале допустимы разные значения.

В другом примере исходный скаляр возвращается к начальному значению на выбранном участке. При той же метрике все поля класса (C10) тоже возвращаются. Если сохранить начальную фокусировку, но повернуть поток двух полей, возможна конечная запись при экспоненциально близких коэффициентах метрики. Для этого локального сравнения получена асимптотически точная граница (J7) через тензор Риччи.

Для G = L₋, ε ∼ 3κ и отклонения от максимума порядка O(√κ) у исходного скаляра найден порог по последней доле λ направленной убыли площади. При λ > ¾ оба знаковых интеграла сохраняют общий знак. При λ ≤ ¾ существуют примеры с двумя точными нулями.

Классические решения заканчиваются до предполагаемого отскока. Физический приёмник и передача в дочернюю вселенную остаются открытыми задачами. Проверка внутренняя с участием ИИ. Приоритет не установлен.

## Воспроизведение

Для просмотра достаточно браузера с MathML. Для расчётов нужны Python 3.9 или новее, NumPy, SymPy и mpmath. Из корня распакованного архива выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_sensing.py
python3 -B tests/check_exchange.py
python3 -B tests/check_exchange_null.py
python3 -B tests/check_cosmic_edge.py
python3 -B tests/check_cosmic_geometry.py
python3 -B tests/check_cosmic_pulse.py
python3 -B tests/check_phase_trace.py
~~~

Для пересборки таблицы и статьи в отдельной копии дополнительно нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/exchange.py
node analysis/sign_html.js --exchange
~~~

В каждой строке CSV совмещены три независимые сетки параметров m, d и λ. Для λ = 0 интервал не определён, ячейки пусты. Время s относится к параметру кривой в пространстве полей. Тест смешанных уравнений использует отдельные гладкие данные и проверяет сходимость на конечных сетках. Предыдущие дополнения 13–24 содержат использованные леммы. Формулировки открытых вопросов в прежних версиях отражают задачи на момент их написания.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-exchange-25', files())
