"""Build supplement 23 with both local models and analytical dependencies."""
from clock_release import ROOT, checked, save
from logarithm_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-22.md'] = data.pop('README.md')
    for key in (
        'notes/scales.md', 'notes/scale-stability.md', 'notes/scales.ru.html',
        'analysis/scales.py', 'analysis/sign_html.js', 'tests/check_scales.py',
        'assets/scales.js', 'assets/scales-data.js', 'data/scales.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        earlier = 'logarithm'+suffix
        lines = (ROOT/earlier).read_text(encoding='utf-8').splitlines()
        i = next(j for j,line in enumerate(lines) if 'id="revision69"' in line)
        anchor = lines[i-1]
        assert data[earlier].decode().count(anchor) == 1
        data[earlier] = data[earlier].decode().replace(anchor, anchor+'\n'+lines[i]).encode()
        key = 'scales'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = '\n'.join(line for line in page.split('\n') if 'id="revision70"' not in line)
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/scales.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'scales'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/scales.ru.html#scales-7"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Площадь и поле · дополнение 23

[English model](scales.html) · [Дополнение 22](README-22.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Площадь и поле · 0.70

[Модель](scales.ru.html) · [Доказательство](notes/scales.ru.html) · [Результат](notes/scales.md) · [Устойчивость](notes/scale-stability.md) · [Проверки](tests/check_scales.py) · [Таблица](data/scales.csv)

В сферическом коллапсе безмассового поля при сближении вакуумных горизонтов уточнён остаток в оценке нормированного квадрата максимальной вариации до O(√κ). Для почти оптимальных данных изменение площади вдоль выбранного светового луча распределяется асимптотически равномерно по логарифмической шкале.

Падающий наблюдатель выделяет одно световое направление. Q — его вклад в убыль квадрата радиуса, F — интеграл модуля изменения поля в этом направлении с весом r. Если ε = 1 − 9M²Λ ∼ 3κ и нормированный квадрат вариации отличается от супремума на O(√κ), то на последней доле λ от Q запись F имеет порядок n в степени λ − ½ при n = 1/√κ. Для последней четверти F стремится к нулю, для половины остаётся между двумя положительными постоянными. Доля Q не равна доле времени.

Ограничение приливов достаточно слабое или отсутствует. Датчик с фиксированным пределом амплитуды перед интегрированием накапливает исчезающую долю F. Возможность чтения бита остаётся открытой. Внутренняя проверка выполнена с участием ИИ. Внешней рецензии и подтверждения приоритета нет.

## Воспроизведение

Для просмотра достаточно браузера с MathML. Для расчётов нужны Python 3.9 или новее, NumPy, SymPy и mpmath. Из корня распакованного архива выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_logarithm.py
python3 -B tests/check_scales.py
~~~

Для пересборки графика и статьи в отдельной копии дополнительно нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/scales.py
node analysis/sign_html.js --scales
~~~

Таблица содержит два явных профиля для сравнения с асимптотическими законами. Модель не вычисляет супремум при конечном зазоре. Численные тесты не решают полную систему уравнений эволюции. Предыдущие дополнения 13–22 содержат использованные леммы. Формулировки открытых вопросов в прежних версиях отражают задачи на момент их написания.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-scales-23', files())
