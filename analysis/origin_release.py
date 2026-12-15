"""Standalone HTML/Markdown edition. Reuses earlier notes and interval arithmetic."""
from clock_release import ROOT, checked, save
from radar_release import files as radar


def files():
    data = radar()
    data.pop('SHA256SUMS')
    data['README-10.md'] = data.pop('README.md')
    for key in (
        'notes/origin-bound.md', 'notes/origin-bound.ru.html',
        'analysis/origin.py', 'tests/check_origin.py',
        'assets/origin-data.js', 'assets/origin.js',
        'data/origin-collapse.csv', 'data/origin-rays.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'origin'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/origin-bound.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'origin'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/origin-bound.ru.html#origin-10"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Вариация скалярного поля при коллапсе · 11

[Модель](origin.ru.html) · [English model](origin.html) · [Рукопись](notes/origin-bound.ru.html) · [Markdown](notes/origin-bound.md) · [Дополнение 10](README-10.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Распакуйте архив. Для чтения достаточно браузера с поддержкой MathML. Формулы и графики открываются без сети. Доказательство на русском языке. Это отдельная задача о классическом коллапсе. Теоремы о конформной границе и гипотеза о рождении дочерней вселенной логически независимы от этой оценки.

## Результаты

- [Теоремы 1 и 2](notes/origin-bound.ru.html#origin-1) дают равномерную по заряду оценку и асимптотику супремума при большом ограничении приливов.
- [Начальные данные](notes/origin-bound.ru.html#origin-8) приближают экстремизирующее семейство без начальных захваченных сфер. [Следствие для чёрной дыры](notes/origin-bound.ru.html#origin-9) относится к случаю нулевой космологической постоянной.
- [42 решения](data/origin-collapse.csv) и [24 световых треугольника](data/origin-rays.csv) рассчитаны на трёх сетках. [Две независимые проверки](tests/check_origin.py) используют первый интеграл и точное решение Юста.

Доказательство проверено внутри проекта с участием ИИ. Научной рецензии пока нет. Приоритет не установлен. Локальная нижняя оценка при нулевых заряде и космологической постоянной получается из известного решения. [Сравнение с публикациями](notes/origin-bound.ru.html#origin-10).

## Проверка

В корне распакованного архива при наличии Python 3, NumPy, SymPy и mpmath выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_origin.py
~~~

Для пересчёта таблиц и пересборки рукописи в отдельной копии с Node.js, katex 0.16.22 и marked 17.0.5 выполните

~~~sh
python3 -B analysis/origin.py
node analysis/sign_html.js --origin
python3 -B tests/check_origin.py
~~~
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-origin-11', files())
