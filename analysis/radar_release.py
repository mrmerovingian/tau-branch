"""Standalone HTML/Markdown edition. Reuses earlier notes and interval arithmetic."""
from clock_release import ROOT, checked, save
from interior_release import files as interior


def files():
    data = interior()
    data.pop('SHA256SUMS')
    data['README-09.md'] = data.pop('README.md')
    for key in (
        'notes/radar-limit.md', 'notes/radar-limit.ru.html',
        'analysis/radar.py', 'tests/check_radar.py',
        'assets/radar-data.js', 'assets/radar.js',
        'data/radar-axis.csv', 'data/radar-strip.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'radar'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/radar-limit.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'radar'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/radar-limit.ru.html#radar-9"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Радарная ширина и изменение скалярного поля · 10

[Модель](radar.ru.html) · [English model](radar.html) · [Статья](notes/radar-limit.ru.html) · [Markdown](notes/radar-limit.md) · [Дополнение 09](README-09.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Распакуйте архив. Модель и статья открываются локально в браузере с поддержкой MathML. Доказательство на русском языке. Сеть для отображения графиков и формул не требуется.

## Результаты

- [Предельный коэффициент](notes/radar-limit.ru.html#radar-eq-4) с ограничением на геодезическое растяжение и [без него](notes/radar-limit.ru.html#radar-eq-5).
- [Критический заряд](notes/radar-limit.ru.html#radar-7) и [космологический пример для точечного наблюдателя](notes/radar-limit.ru.html#radar-8).
- [18 осевых профилей](data/radar-axis.csv) и [216 окон на двух сетках](data/radar-strip.csv). Для обеих численных серий дано [аналитическое обоснование захвата между узлами](notes/radar-limit.ru.html#radar-9).

Рассматриваются локальные сферические решения. Размер области задан по времени прохождения света. Разрушение материального тела и перенос через отскок не исследованы этими уравнениями. Рабочая рукопись прошла внутреннюю проверку с участием ИИ. Внешней рецензии нет. Приоритет не установлен.

## Проверка

В корне архива с Python 3, NumPy и SymPy. Нужный модуль интервальной арифметики содержится в tests/check_interior_bound.py.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_radar.py
~~~

Для повторного расчёта и пересборки HTML в отдельной копии нужны также Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/radar.py
node analysis/sign_html.js --radar
~~~
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-radar-10', files())
