"""Build supplement 27 with the models, analytical dependencies and checks."""
from clock_release import ROOT, checked, save
from visibility_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-26.md'] = data.pop('README.md')
    for key in (
        'notes/reach.md', 'notes/collection.md', 'notes/second-end.md',
        'notes/null-dichotomy.md', 'notes/reach.ru.html', 'analysis/reach.py',
        'analysis/sign_html.js', 'tests/check_reach.py', 'assets/reach.js',
        'data/reach.csv', 'data/reach-joint.csv', 'data/reach-threshold.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        earlier = 'visibility'+suffix
        lines = (ROOT/earlier).read_text(encoding='utf-8').splitlines()
        i = next(j for j,line in enumerate(lines) if 'id="revision73"' in line)
        anchor = lines[i-1]
        assert data[earlier].decode().count(anchor) == 1
        data[earlier] = data[earlier].decode().replace(anchor, anchor+'\n'+lines[i]).encode()
        key = 'reach'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/reach.ru.html')
        page = page.replace('← К расчётам', 'Доказательства').replace('← Calculations', 'Proofs · RU')
        page = page.replace('index'+suffix, 'reach'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/reach.ru.html#collection-4"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Предел связи при коллапсе · дополнение 27

[English model](reach.html) · [Дополнение 26](README-26.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Предел связи при коллапсе · 0.74

[Модель](reach.ru.html) · [Рукопись](notes/reach.ru.html) · [Угол и время](notes/reach.md) · [Сбор сигналов](notes/collection.md) · [Все компоненты](notes/second-end.md) · [Негладкий край](notes/null-dichotomy.md) · [Проверки](tests/check_reach.py)

Для строго захваченной сферы при условиях (D1)–(D3) получена точная совместная верхняя граница углового пути сигнала и собственного времени. В пределе короткого импульса (B1) один приёмник в одной точке может получить сигналы не более чем с 82,543 % площади исходной сферы. Верхняя оценка длительности составляет 1,52219 GM/c³. Для достаточно узких импульсов остаются строгие ограничения в 83 % и 1,53 GM/c³.

В том же сферическом развитии с двумя регулярными центрами сигнал с любой компактной строго захваченной поверхности после начального среза не достигает ни одной регулярной пространственноподобной будущей границы. Форма поверхности произвольна. Условия и доказательство даны в (S1)–(S8). Для негладкого края получен критерий через дивергенцию сдвига. Пример с доминантным условием энергии различает общий предельный адрес и физический доступ к записи.

Статический угловой интеграл известен из [Freivogel и соавторов](https://arxiv.org/abs/1406.6043). Рассмотрены классические метрики. Изменение законов в сингулярности и передача в дочернюю вселенную остаются открытыми задачами. Проверка внутренняя с участием ИИ. Приоритет не установлен.

## Воспроизведение

Модель и рукопись открываются с диска. В корне распакованного архива проверьте суммы и выполните проверки. Достаточно Python 3 с SymPy и mpmath. Отдельная проверка (C11) использует только целочисленные и рациональные операции.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_reach.py
~~~

Для пересборки в отдельной копии также нужны NumPy, Node.js, katex 0.16.22 и marked 17.0.5. Проверено с NumPy 2.5.5, SymPy 1.14.0 и mpmath 1.3.0. Последние знаки в CSV могут зависеть от платформы и численных библиотек.

~~~sh
python3 -B analysis/reach.py
node analysis/sign_html.js --reach
python3 -B tests/check_reach.py
~~~

[Радиусы](data/reach.csv) задают раздельные границы угла и времени при данных (C10). [Совместная граница](data/reach-joint.csv) использует (D9) вплоть до предела нулевого радиуса. В [таблице порогов](data/reach-threshold.csv) последние четыре столбца вычислены при d = d∗/4. Проверяются алгебраические тождества и выбранные квадратуры. Геометрические леммы о продолжении и причинности обоснованы аналитически. Предыдущие дополнения отражают состояние исследования на момент их написания.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-reach-27', files())
