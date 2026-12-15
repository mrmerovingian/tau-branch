"""Standalone HTML/Markdown edition. Reuses earlier notes and interval arithmetic."""
from clock_release import ROOT, checked, save
from nariai_release import files as nariai


def files():
    data = nariai()
    data.pop('SHA256SUMS')
    data['README-12.md'] = data.pop('README.md')
    for key in (
        'notes/finite-energy.md', 'notes/finite-energy.ru.html',
        'notes/finite-bound.md', 'notes/finite-bound.ru.html',
        'analysis/finite.py', 'tests/check_finite.py', 'tests/check_finite_bound.py',
        'assets/finite-data.js', 'assets/finite.js', 'data/finite-cell.csv',
        'analysis/sign_html.js', 'nariai.ru.html', 'nariai.html',
    ):
        if key.startswith('nariai.'):
            # Link to the new model only in the combined edition.
            lang = '.ru.html' if '.ru.' in key else '.html'
            label = 'Порог энергии' if lang == '.ru.html' else 'Energy threshold'
            link = '<a href="finite'+lang+'" class="next60">'+label+'</a>'
            data[key] = data[key].decode().replace('<a href="tests/check_collapse_cost.py">', link+'<a href="tests/check_collapse_cost.py">').encode()
        else:
            data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'finite'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/finite-energy.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'finite'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/finite-energy.ru.html#finite-9"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Порог начальной энергии при сферическом коллапсе · 13

[Модель](finite.ru.html) · [English model](finite.html) · [Дополнение 12](README-12.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Результат

Для сферического коллапса безмассового скаляра при Λ = 0 фиксируем два радиуса в захваченной области, массу ADM и начальный интеграл энергии вещества на срезе. При допустимом пиковом приливе b → ∞ супремум вариации поля вдоль радиальной геодезической имеет порядок (ln b)¹⁄⁴. Коэффициент пока не определён.

1. [Пример и нижняя оценка](notes/finite-energy.ru.html) · [Markdown](notes/finite-energy.md). На начальном срезе поле нулевое, производная по нормали ненулевая, плотность ограничена. Рост требует неограниченных приливов. В примере нет общей границы на внешнюю кривизну начальных срезов.
2. [Верхняя оценка](notes/finite-bound.ru.html) · [Markdown](notes/finite-bound.md). Для ограниченного положительного бюджета E(b) супремум вариации стремится к бесконечности тогда и только тогда, когда E(b) √ln b → ∞. Условия теоремы и [критерий](notes/finite-bound.ru.html#envelope-eq-23) приведены во второй части.

E зависит от среза. Утверждения относятся к классическому коллапсу. Они не доказывают передачу информации через отскок. Внутренняя проверка с участием ИИ завершена. Независимой рецензии нет. Приоритет не установлен.

## Проверка

После распаковки модель и статьи открываются без сети в браузере с MathML. В корне распакованного архива с Python 3, NumPy и SymPy выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_finite.py
python3 -B tests/check_finite_bound.py
~~~

Проверяются тождества и три сетки на одном периоде начальных данных. В [таблице](data/finite-cell.csv) последние четыре столбца вычислены по асимптотическим формулам. Полная эволюция доказана аналитическими оценками в рукописи. Скрипты не выполняют формальную проверку доказательства.

Для пересборки в отдельной копии нужны также Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/finite.py
node analysis/sign_html.js --finite
node analysis/sign_html.js --finite-bound
~~~
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-finite-13', files())
