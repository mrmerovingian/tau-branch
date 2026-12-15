"""Build the local version of supplement 20 without print files."""
from clock_release import ROOT, checked, save
from kottler_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-19.md'] = data.pop('README.md')
    for key in (
        'notes/simultaneous.md', 'notes/simultaneous.ru.html', 'tests/check_simultaneous.py',
        'analysis/simultaneous.py', 'analysis/sign_html.js', 'data/simultaneous.csv',
        'assets/simultaneous.js', 'assets/simultaneous-data.js',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'simultaneous'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        # This edition predates the stronger plateau bound in supplement 21.
        page = '\n'.join(line for line in page.split('\n') if 'id="revision67"' not in line)
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/simultaneous.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'simultaneous'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/simultaneous.ru.html#simultaneous-12"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Совместный предел при коллапсе · дополнение 20

[English model](simultaneous.html) · [Дополнение 19](README-19.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Два предела коллапса · 0.67

[Модель](simultaneous.ru.html) · [Доказательство](notes/simultaneous.ru.html) · [Markdown](notes/simultaneous.md) · [Расчёт](analysis/simultaneous.py) · [Проверка](tests/check_simultaneous.py) · [Таблица](data/simultaneous.csv)

В сферическом коллапсе безмассового скалярного поля зазор κ до захвата уменьшается одновременно со сближением вакуумных горизонтов Коттлера. При фиксированной массе M > 1/3 и ε = 1 − 9M²Λ в этом пределе можно выбрать край шара с гладким переходом к заданной вакуумной области тогда и только тогда, когда ε > 1 − (1 − κ)³. Равенство исключено. Для заданного края действует [отдельный критерий](notes/simultaneous.ru.html#simultaneous-eq-5).

Рассмотрим супремум S вариации поля при падении от радиуса 1 до ρ. При фиксированной начальной энергии E получена равномерная оценка для J = ρ²√κ S²/E с погрешностью O(κ¹⁄¹⁶) при λ = κ ln b в компактном подынтервале (0, ∞), где b ограничивает приливы. На плато и без ограничения приливов погрешность составляет O(κ¹⁄⁸). При ε порядка κ предел установлен на допустимых последовательностях. Первая поправка в этом режиме остаётся открытой.

Результат относится к выбранному классу начальных данных. Доказательство проверено внутри проекта с участием ИИ. Независимой рецензии и подтверждения приоритета нет.

## Воспроизведение

Русская статья доступна в HTML с MathML и в Markdown. Для проверки из корня архива нужны Python 3, NumPy, SymPy и mpmath.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_kottler.py
python3 -B tests/check_simultaneous.py
~~~

Для пересборки числовой таблицы и статьи в отдельной копии нужны также Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/simultaneous.py
node analysis/sign_html.js --simultaneous
~~~

Проверки относятся к формулам и неравенствам в предельной задаче. Аналитическое доказательство зависит от результатов дополнений 13–19. Внутренний аудит выполнен с участием ИИ. Передача бита и отскок не доказаны.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-simultaneous-20', files())
