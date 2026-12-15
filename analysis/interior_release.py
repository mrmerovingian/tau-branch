"""Standalone HTML/Markdown edition. Reuses earlier notes and interval arithmetic."""
from clock_release import ROOT, checked, save
from cosmic_release import files as cosmic


def files():
    data = cosmic()
    data.pop('SHA256SUMS')
    data['README-08.md'] = data.pop('README.md')
    for key in (
        'notes/interior-bound.md', 'notes/interior-bound.ru.html',
        'analysis/interior.py', 'tests/check_interior.py', 'tests/check_interior_bound.py',
        'assets/interior-data.js', 'assets/interior.js',
        'data/interior-flow.csv', 'data/interior-optimum.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'interior'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/interior-bound.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'interior'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/interior-bound.ru.html#interior-9"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Изменение поля внутри захваченной сферы · 09

[Русская модель](interior.ru.html) · [English model](interior.html) · [Статья](notes/interior-bound.ru.html) · [Markdown](notes/interior-bound.md) · [Дополнение 08](README-08.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Распакуйте архив и откройте модель или статью. Все графики и формулы работают без сети в браузере с поддержкой MathML. Текст доказательств на русском языке.

## Результаты

- [Точный максимум](notes/interior-bound.ru.html#interior-2) изменения скалярного поля до заданной угловой кривизны при Λr₀² ≤ 1. Для одного набора параметров дан [строгий численный интервал](notes/interior-bound.ru.html#interior-eq-8).
- [Критерий конечности](notes/interior-bound.ru.html#interior-4) при произвольном начальном радиусе, включая случай постоянного заряда при строгом ограничении кривизны.
- [Два знака](notes/interior-bound.ru.html#interior-7) различимы в захваченной области вплоть до любого положительного радиуса на выбранной линии. Поздний внешний след поля одинаков, но ранние измерения могут различить записи.
- [Пример с компактным срезом](notes/interior-bound.ru.html#interior-8) показывает, почему одного отношения площадей для универсальной оценки недостаточно.

Рабочая рукопись с внутренней проверкой при участии ИИ. Приоритет и внешнее рецензирование остаются открытыми. Передача через отскок не доказана. Подробные условия и ограничения приведены в статье.

## Проверка

В корне распакованного архива с Python 3, NumPy, SymPy и mpmath. Для проверки интервала достаточно стандартной библиотеки Python.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_interior_bound.py
python3 -B tests/check_interior.py
~~~

Повторный расчёт данных и сборка HTML в отдельной копии. Для второй команды нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/interior.py
node analysis/sign_html.js --interior
~~~
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-interior-09', files())
