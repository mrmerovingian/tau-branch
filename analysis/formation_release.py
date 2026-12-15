"""Standalone HTML/Markdown edition. Reuses earlier notes and interval arithmetic."""
from clock_release import ROOT, checked, save
from silent_release import files as silent


def files():
    data = silent()
    data.pop('SHA256SUMS')
    data['README-06.md'] = data.pop('README.md')
    for key in (
        'notes/regular-collapse.md', 'notes/regular-collapse.ru.html',
        'analysis/pulse_collapse.py', 'analysis/formation_flux.py', 'analysis/formation_samples.py',
        'tests/check_formation.py', 'tests/certify_split.py',
        'assets/formation-data.js', 'assets/formation.js',
        'data/pulse-collapse.csv', 'data/formation-flux.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'formation'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/regular-collapse.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'formation'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/regular-collapse.ru.html#collapse-9"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Обратное рассеяние при рождении чёрной дыры · 07

[Открыть модель](formation.ru.html) · [English model](formation.html) · [Доказательство](notes/regular-collapse.ru.html) · [Markdown](notes/regular-collapse.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Распакуйте архив и откройте локальную страницу в браузере с поддержкой MathML. Формулы и интерактивная модель работают без сети. Текст статьи на русском языке. Включены предыдущие доказательства из [дополнения 06](README-06.md) и его приложений.

## Результаты

1. [Возникновение горизонта](notes/regular-collapse.ru.html#collapse-3). Из каждой точки начального среза свет может достичь бесконечности. Чёрная дыра формируется позже из короткого импульса скалярного поля.
2. [Первое излучение](notes/regular-collapse.ru.html#collapse-7). В указанном классе входящих данных полное исчезновение наружного сигнала исключено.
3. [Компенсация](notes/regular-collapse.ru.html#collapse-8). Для двух противоположных горбов доказана единственность настройки, при которой поток и показания прибора убывают быстрее. Для заданной формы проверен [интервал корня](tests/certify_split.py).
4. [Потеря массы](notes/regular-collapse.ru.html#collapse-9). При обычной настройке расчёт даёт около 35,47 % остаточной энергии на бесконечности. Строгая оценка лежит между 14,68 % и 89,52 %. При точной компенсации предел доли равен единице. Доля исходной массы в обоих случаях стремится к нулю.

Рабочее доказательство для сферической системы Эйнштейна и вещественного безмассового поля. Внешней рецензии нет. Приоритет и перенос информации через отскок не установлены.

## Проверка

Из корня распакованного архива с Python 3, NumPy и SymPy, без флага -O.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/certify_split.py
python3 -B tests/check_formation.py
~~~

Для полного пересчёта в отдельной копии выполните следующие команды. Они перезаписывают две таблицы и данные графиков. Последние разряды могут меняться в другой среде.

~~~sh
python3 -B analysis/pulse_collapse.py
python3 -B analysis/formation_flux.py
python3 -B analysis/formation_samples.py
python3 -B tests/check_formation.py
~~~

Для пересборки статьи из Markdown требуются Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
node analysis/sign_html.js --collapse
~~~

[20 решений на двух сетках](data/pulse-collapse.csv) · [36 сечений на четырёх сетках](data/formation-flux.csv)
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-formation-07', files())
