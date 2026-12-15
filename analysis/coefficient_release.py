"""Build the local version of supplement 15 without print files."""
from clock_release import ROOT, checked, save
from bending_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-14.md'] = data.pop('README.md')
    for key in (
        'notes/coefficient.md', 'notes/coefficient.ru.html',
        'notes/unique.md', 'notes/unique.ru.html',
        'analysis/coefficient.py', 'tests/check_unique.py',
        'assets/coefficient.js', 'data/coefficient.csv',
        'analysis/sign_html.js',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'coefficient'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/coefficient.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'coefficient'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/coefficient.ru.html#coefficient-16"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Вариация поля при падении · 15

[Модель](coefficient.ru.html) · [English model](coefficient.html) · [Рукопись](notes/coefficient.ru.html) · [Markdown](notes/coefficient.md) · [Дополнение 14](README-14.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Результат

При фиксированных массе ADM, положительной собственной энергии и двух радиусах [порядок максимальной вариации](notes/coefficient.ru.html#coefficient-eq-32) равен min(N, K, ln b)¹⁄⁴ с точностью до постоянных множителей при росте всех трёх ограничений. N ограничивает число участков одного знака начального расширения на заданном кольце. K ограничивает внешнюю кривизну, b ограничивает приливы. При одном знаке вариация ограничена.

В отдельном семействе с нулевым начальным полем [оптимизация](notes/coefficient.ru.html#coefficient-eq-28) при M = 1 и ρ = 1/2 улучшает нижнюю оценку коэффициента при √E (ln b)¹⁄⁴ с 2,045583 до 3,223710. Глобальная оптимальность и передача бита через отскок не установлены. Внешней рецензии нет.

Работа относится к четырёхмерной сферической системе Эйнштейна с безмассовым скаляром без потенциала при Λ = 0. Измеряется полная вариация поля вдоль падающего наблюдателя от радиуса 1 до положительного радиуса ρ в строго захваченной области.

[Доказательство единственности](notes/unique.ru.html) · [Исходный текст](notes/unique.md) · [Таблица](data/coefficient.csv)

## Воспроизведение

HTML открывается локально в браузере с MathML. В корне распакованных файлов с Python 3, NumPy и SymPy выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_unique.py
~~~

Для пересборки таблицы и обеих статей в отдельной копии с Node.js, katex 0.16.22 и marked 17.0.5 выполните

~~~sh
python3 -B analysis/coefficient.py
node analysis/sign_html.js --coefficient
node analysis/sign_html.js --unique
~~~

Скрипт SymPy проверяет алгебраические тождества и знаки коэффициентов многочленов. Численный тест сравнивает интегральную формулу и сеточное решение предельной волновой задачи. Оценки нелинейной эволюции обоснованы в рукописи.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-coefficient-15', files())
