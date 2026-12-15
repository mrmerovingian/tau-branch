"""Build the local version of supplement 21 without print files."""
from clock_release import ROOT, checked, save
from simultaneous_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-20.md'] = data.pop('README.md')
    for key in (
        'notes/edge-cost.md', 'notes/edge-lower.md', 'notes/edge-upper.md', 'data/radial-cap.csv',
        'notes/oscillations.md', 'notes/oscillations.ru.html', 'tests/check_oscillations.py',
        'analysis/oscillations.py', 'analysis/sign_html.js', 'data/oscillations.csv',
        'assets/oscillations.js', 'assets/oscillations-data.js',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        earlier = 'simultaneous'+suffix
        revision = next(line for line in (ROOT/earlier).read_text().splitlines()
                        if 'id="revision67"' in line)
        anchor = '<p class="fine simultaneous-note" id="verdict67" aria-live="polite"></p>'
        data[earlier] = data[earlier].decode().replace(anchor, anchor+'\n'+revision).encode()
        key = 'oscillations'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = '\n'.join(line for line in page.split('\n') if 'id="revision68"' not in line)
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/oscillations.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'oscillations'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/oscillations.ru.html#oscillations-7"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Геометрия на пределе · дополнение 21

[English model](oscillations.html) · [Дополнение 20](README-20.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Геометрия на пределе · 0.68

[Модель](oscillations.ru.html) · [Доказательства](notes/oscillations.ru.html) · [Связи на срезе](notes/oscillations.md) · [Верхняя оценка](notes/edge-upper.md) · [Нижняя оценка](notes/edge-lower.md) · [Ограничение G](notes/edge-cost.md) · [Проверки](tests/check_oscillations.py)

При сферическом коллапсе безмассового скаляра на плато улучшена погрешность оценки нормированного квадрата максимальной вариации поля до O(√κ |ln κ|). При сближении двух вакуумных горизонтов геометрический член 2N√(ε/3) выделен, если κ ln²(1/κ) = o(ε). Здесь N = 3M, ε = 1 − 9M²Λ, а κ задаёт начальный зазор до захвата. При ε ≈ 3κ коэффициент для супремума остаётся открытым.

Если ограничить dr/dℓ ≤ G на начальном шаре, предельная доля квадрата вариации на плато равна max(0, 1 − M/(2GE)). Здесь E — собственная энергия поля. При 2GE ≤ M класс пуст. Для приближения к полному пределу требуются рост плотности вещества в системе нормали и многократные изменения знака внешней кривизны на каждом фиксированном кольце внутри 1 < r < N. Получены совпадающие по порядку оценки для начальных данных.

Рукописи прошли внутреннюю проверку с участием ИИ. Внешней рецензии и подтверждения приоритета нет.

## Воспроизведение

Русская статья доступна в HTML с MathML и в Markdown. Для проверки из корня архива нужны Python 3, NumPy, SymPy и mpmath.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_simultaneous.py
python3 -B tests/check_oscillations.py
~~~

Для пересборки числовой таблицы и статьи в отдельной копии нужны также Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/oscillations.py
node analysis/sign_html.js --oscillations
~~~

Проверки относятся к формулам и неравенствам в предельной задаче. Аналитическое доказательство зависит от результатов дополнений 13–20. Внутренний аудит выполнен с участием ИИ. Передача бита и отскок не доказаны.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-oscillations-21', files())
