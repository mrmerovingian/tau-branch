"""Build the local version of supplement 16 without print files."""
from clock_release import ROOT, checked, save
from coefficient_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-15.md'] = data.pop('README.md')
    for key in (
        'notes/upper.md', 'notes/upper.ru.html',
        'notes/saturation.md', 'notes/saturation.ru.html',
        'tests/check_sharp.py', 'assets/sharp.js', 'analysis/sign_html.js',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'sharp'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/saturation.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'sharp'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/saturation.ru.html#saturation-6"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Равенство оценок и необходимый профиль энергии · 16

[Модель](sharp.ru.html) · [English model](sharp.html) · [Верхняя граница в Markdown](notes/upper.md) · [Дополнение 15](README-15.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Точный предел и профиль энергии · 0.63

[Модель](sharp.ru.html) · [Результат](notes/saturation.ru.html) · [Оценка сверху](notes/upper.ru.html) · [Оценка снизу](notes/coefficient.ru.html) · [Markdown](notes/saturation.md) · [Проверка](tests/check_sharp.py)

В сферической системе Эйнштейна с безмассовым полем при Λ = 0 и нулевом начальном значении поля совпали ведущие коэффициенты верхней и нижней оценок при фиксированной массе ADM, собственной энергии и двух радиусах. При M = 1 и ρ = 1/2 отношение супремума вариации к √E (ln b)¹⁄⁴ стремится к 3,223710 после округления. Здесь b ограничивает приливы на всём отрезке падения.

Для приближения к максимуму необходимо [определённое распределение энергии](notes/saturation.ru.html#saturation-eq-5) по начальному радиусу. В этом примере треть приходится на радиусы от ½ до 1 и две трети на радиусы от 1 до 2. Внешней рецензии нет. Для произвольного начального поля общий коэффициент остаётся открытым. Выводов об отскоке или передаче бита нет.

## Проверка

Для чтения нужен браузер с MathML. В распакованном каталоге с Python 3, NumPy и SymPy выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_sharp.py
python3 -B tests/check_unique.py
~~~

Для пересборки двух статей в отдельной копии с Node.js, katex 0.16.22 и marked 17.0.5 выполните

~~~sh
node analysis/sign_html.js --upper
node analysis/sign_html.js --saturation
~~~

Программы проверяют отдельные тождества и предельные уравнения. Глобальные оценки и предельные переходы обоснованы аналитически. Доказательство и приоритет требуют внешней проверки.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-sharp-16', files())
