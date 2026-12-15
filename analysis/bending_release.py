"""Build the local version of supplement 14 without print files."""
from clock_release import ROOT, checked, save
from finite_release import files as finite


def files():
    data = finite()
    data.pop('SHA256SUMS')
    data['README-13.md'] = data.pop('README.md')
    for key in (
        'notes/curvature-budget.md', 'notes/curvature-budget.ru.html',
        'analysis/bending.py', 'tests/check_bending.py',
        'assets/bending-data.js', 'assets/bending.js', 'data/bending.csv',
        'analysis/sign_html.js',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'bending'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/curvature-budget.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'bending'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/curvature-budget.ru.html#bending-10"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Внешняя кривизна начального среза · 14

[Модель](bending.ru.html) · [English model](bending.html) · [Рукопись](notes/curvature-budget.ru.html) · [Markdown](notes/curvature-budget.md) · [Дополнение 13](README-13.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Результат

В четырёхмерной сферической системе Эйнштейна с безмассовым скаляром без потенциала и Λ = 0 фиксируем массу ADM, начальный и конечный радиусы захваченного участка падения. Изучается полная вариация поля, измеренная на этом участке.

1. [Граница без ограничения энергии](notes/curvature-budget.ru.html#bending-eq-2) требует ограничения внешней кривизны начальной поверхности. При ограниченной начальной энергии достаточно [контроля одного знака](notes/curvature-budget.ru.html#bending-eq-3) продольной кривизны либо следа второй фундаментальной формы.
2. [Две границы](notes/curvature-budget.ru.html#bending-eq-5) дают точный порядок роста до постоянных множителей. При фиксированной положительной энергии и одновременном росте K и b это min(K, ln b)¹⁄⁴. K ограничивает модули главных внешних кривизн, b ограничивает приливы. Для меняющихся ограниченных энергий дан [критерий](notes/curvature-budget.ru.html#bending-eq-28).
3. Доказательство использует [перенос через маргинальную кривую](notes/finite-bound.ru.html) из предыдущей работы. Отскок и прохождение бита не установлены. Коэффициенты при ведущем порядке неизвестны. Внешней рецензии и подтверждения приоритета нет.

## Проверка

После распаковки статьи и модель читаются в браузере с MathML без сети. В корне архива с Python 3, NumPy и SymPy выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_bending.py
~~~

[Таблица](data/bending.csv) содержит результаты решения уравнений связей на одном периоде для 21 набора параметров. Проверка использует три сетки и независимое интегрирование с фиксированными коэффициентами. Аналитическая часть охватывает все периоды и последующую эволюцию. Вычислительные тесты проверяют отдельные тождества и начальные данные.

Для пересборки таблицы и статьи в отдельной копии с Node.js, katex 0.16.22 и marked 17.0.5 выполните

~~~sh
python3 -B analysis/bending.py
node analysis/sign_html.js --bending
~~~
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-bending-14', files())
