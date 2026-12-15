"""Build supplement 26 with the models, analytical dependencies and checks."""
import re
from clock_release import ROOT, checked, save
from exchange_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-25.md'] = data.pop('README.md')
    for key in (
        'notes/visibility.md', 'notes/two-poles.md', 'notes/vacuum-anchor.md',
        'notes/closed-record.md', 'notes/visibility.ru.html', 'analysis/visibility.py',
        'analysis/sign_html.js', 'tests/check_visibility.py', 'assets/visibility.js',
        'data/visibility.csv', 'data/visibility-signal.csv', 'data/visibility-vacuum.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for key in ('notes/transition-ends.md', 'notes/expansion-future.md'):
        text = (ROOT/key).read_text(encoding='utf-8')
        data[key] = re.sub(r'\[([^\]\n]+)\]\((?!https://)[^)]+\)', r'\1', text).encode()
    for suffix in ('.ru.html', '.html'):
        earlier = 'exchange'+suffix
        lines = (ROOT/earlier).read_text(encoding='utf-8').splitlines()
        i = next(j for j,line in enumerate(lines) if 'id="revision72"' in line)
        anchor = lines[i-1]
        assert data[earlier].decode().count(anchor) == 1
        data[earlier] = data[earlier].decode().replace(anchor, anchor+'\n'+lines[i]).encode()
        key = 'visibility'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = '\n'.join(line for line in page.split('\n') if 'id="revision73"' not in line)
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/visibility.ru.html')
        page = page.replace('← К расчётам', 'Доказательства').replace('← Calculations', 'Proofs · RU')
        page = page.replace('index'+suffix, 'visibility'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/visibility.ru.html#closed-record-7"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Видимость сигнала · дополнение 26

[English model](visibility.html) · [Дополнение 25](README-25.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Видимость сигнала · 0.73

[Модель](visibility.ru.html) · [Рукопись](notes/visibility.ru.html) · [Световые пути](notes/visibility.md) · [Две точки](notes/two-poles.md) · [Коллапс](notes/vacuum-anchor.md) · [Отскок](notes/closed-record.md) · [Проверки](tests/check_visibility.py)

В замкнутой космологии слабый сигнал из сжимающейся области можно прочесть после минимума объёма. Оба знака создают одну геометрию. В выбранной нормировке приёмник получает Y = ±ε²/4 + o(ε²) в изначально нулевом поле. Прибор должен различать знак. Чёрной дыры относительно полной будущей границы здесь нет.

Для данных коллапса 0.72 доказан запрет. От компактной строго захваченной поверхности после начального среза нет причинного пути к связной регулярной части будущей границы, содержащей вакуумную область и внешнюю запись. О других компонентах этот вывод ничего не говорит.

Для связной замкнутой двусторонней слабо захваченной поверхности на срезе Коши при условиях (V1)–(V2) и гладком пространственноподобном будущем крае в четырёх измерениях не более двух точек края достижимы только светом. Каждая требует круглой метрики поверхности. При двух точках и уравнениях (V7) поля постоянны в причинном будущем поверхности, а его внутренность локально изометрична пространству де Ситтера. Сферическая симметрия не предполагается.

Общий критерий видимости и пример с двумя полюсами приведены в [работе 2018 года](https://arxiv.org/abs/1803.02339). Проверка внутренняя с участием ИИ. Приоритет и возможность передачи в дочернюю вселенную не установлены.

## Проверка и воспроизведение

Модели и рукопись открываются без сети. Для проверки из корня распакованного архива нужны Python 3 с SymPy и mpmath. Для пересборки HTML в отдельной копии дополнительно нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_visibility.py
python3 -B analysis/visibility.py
node analysis/sign_html.js --visibility
shasum -a 256 -c SHA256SUMS
~~~

[Сферы](data/visibility.csv) проверяют 0, 1 и 2 световые точки. [Вакуум](data/visibility-vacuum.csv) задаёт допустимые радиусы до порога включительно. Для положительного запаса берут R₀ строго ниже порога. [Отклик](data/visibility-signal.csv) даёт предел слабого сигнала. Проверки включают алгебру кривизны, геодезические в пространстве полей и две квадратуры. Полной численной эволюции нелинейной системы на трёхмерной сфере здесь нет. Предыдущие дополнения отражают состояние задачи на момент их написания.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-visibility-26', files())
