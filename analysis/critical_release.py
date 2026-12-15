"""Build the local version of supplement 18 without print files."""
from clock_release import ROOT, checked, save
from dual_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-17.md'] = data.pop('README.md')
    for key in (
        'notes/critical.md', 'notes/critical.ru.html', 'tests/check_critical.py',
        'analysis/critical.py', 'analysis/sign_html.js', 'data/critical.csv',
        'assets/critical.js', 'assets/critical-data.js',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'critical'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/critical.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'critical'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/critical.ru.html#critical-17"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Два ограничения на изменение поля · дополнение 18

[English model](critical.html) · [Дополнение 17](README-17.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Компактность и предел приливов · 0.65

[Модель](critical.ru.html) · [Доказательство](notes/critical.ru.html) · [Markdown](notes/critical.md) · [Расчёт](analysis/critical.py) · [Проверка](tests/check_critical.py) · [Таблица](data/critical.csv)

В сферическом коллапсе безмассового скаляра при Λ = 0 ограничим приливы вдоль падения от радиуса 1 до ρ числом b. На всех начальных сферах потребуем 1 − 2m/r ≥ κ. При κ → 0 и b → ∞ ведущая граница полной вариации поля достигает значения без ограничения приливов, когда предел κ ln b не меньше max{ln(1/ρ), ln(2M)}. Здесь M — масса ADM в единицах первого радиуса.

При M = 1 и ρ = ½ этот порог равен ln 2. Для λ = lim κ ln b ≥ 0,48 получена явная формула. При каждом λ > 0 предельная доля собственной энергии на любой отдельной сфере равна нулю. Тем самым уточнены условия появления тонкой оболочки из дополнения 17. Результат относится к последовательностям, приближающимся к супремуму. Внешняя рецензия и приоритет не установлены.

## Воспроизведение

Статья доступна в HTML с MathML и в Markdown. Для проверки из корня архива нужны Python 3, NumPy, SymPy и mpmath.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_dual_cert.py
python3 -B tests/check_critical.py
~~~

Для пересборки графика и статьи в отдельной копии нужны также Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/critical.py
node analysis/sign_html.js --critical
~~~

Проверки относятся к формулам и неравенствам в предельной задаче. Аналитическое доказательство зависит от результатов дополнений 13–17. Внутренний аудит выполнен с участием ИИ. Передача бита и отскок не доказаны.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-critical-18', files())
