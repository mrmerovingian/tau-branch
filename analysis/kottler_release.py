"""Build the local version of supplement 19 without print files."""
from clock_release import ROOT, checked, save
from critical_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-18.md'] = data.pop('README.md')
    for key in (
        'notes/kottler.md', 'notes/kottler.ru.html', 'tests/check_kottler.py',
        'analysis/kottler.py', 'analysis/sign_html.js', 'data/kottler.csv',
        'assets/kottler.js', 'assets/kottler-data.js',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'kottler'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/kottler.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'kottler'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/kottler.ru.html#kottler-14"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Коллапс при положительной Λ · дополнение 19

[English model](kottler.html) · [Дополнение 18](README-18.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Коллапс при положительной Λ · 0.66

[Модель](kottler.ru.html) · [Доказательство](notes/kottler.ru.html) · [Markdown](notes/kottler.md) · [Расчёт](analysis/kottler.py) · [Проверка](tests/check_kottler.py) · [Таблица](data/kottler.csv)

В сферическом коллапсе безмассового скаляра оценена полная вариация поля при падении от радиуса 1 до ρ. В пределе κ → 0 и b → ∞ ведущая граница в нормировке κ¹⁄⁴/√E строго растёт с λ = lim κ ln b вплоть до порога. Здесь κ ограничивает начальную компактность внутри шара, b — приливы на пути, E — начальная собственная энергия поля.

Порог равен max{ln(1/ρ) − Λ(1 − ρ²)/2, ln B − Λ(B² − 1)/2}. Радиус B — меньший положительный корень вакуумной функции Коттлера. При фиксированном B рост Λ снижает порог. При фиксированной массе M сам порог может расти или убывать, а нормированная граница строго растёт. У предела Нариаи получены оценки для последовательных пределов. Рукопись проходит проверку. Независимой рецензии и подтверждения приоритета нет.

У предела слияния вакуумных горизонтов получен [закон квадратного корня](notes/kottler.ru.html#kottler-eq-60) для нормированного квадрата предельной вариации. [Неравенство (39a)](notes/kottler.ru.html#kottler-eq-39a) показывает потерю при равномерном ограничении производной радиуса на начальном срезе. Одновременный предел по трём параметрам открыт.

## Воспроизведение

Русская статья доступна в HTML с MathML и в Markdown. Для проверки из корня архива нужны Python 3, NumPy, SymPy и mpmath.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_critical.py
python3 -B tests/check_kottler.py
~~~

Для пересборки числовой таблицы и статьи в отдельной копии нужны также Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/kottler.py
node analysis/sign_html.js --kottler
~~~

Проверки относятся к формулам и неравенствам в предельной задаче. Аналитическое доказательство зависит от результатов дополнений 13–18. Внутренний аудит выполнен с участием ИИ. Передача бита и отскок не доказаны.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-kottler-19', files())
