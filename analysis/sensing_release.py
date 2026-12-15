"""Build supplement 24 with both local models and analytical dependencies."""
from clock_release import ROOT, checked, save
from scales_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-23.md'] = data.pop('README.md')
    for key in (
        'notes/sensing.md', 'notes/observer-time.md', 'notes/signed-tail.md', 'notes/sensing.ru.html',
        'analysis/sensing.py', 'analysis/sign_html.js', 'tests/check_sensing.py',
        'assets/sensing.js', 'data/sensing.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        earlier = 'scales'+suffix
        lines = (ROOT/earlier).read_text(encoding='utf-8').splitlines()
        i = next(j for j,line in enumerate(lines) if 'id="revision70"' in line)
        anchor = lines[i-1]
        assert data[earlier].decode().count(anchor) == 1
        data[earlier] = data[earlier].decode().replace(anchor, anchor+'\n'+lines[i]).encode()
        key = 'sensing'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        revised = next(line for line in page.splitlines() if 'id="revision71"' in line)
        old = 'Случай равенства открыт.' if suffix == '.ru.html' else 'Equality remains open.'
        page = page.replace(revised, revised.split('<a id="revision71"')[0]+old+'</p>')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/sensing.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'sensing'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/sensing.ru.html#sensing-8"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Чтение знака · дополнение 24

[English model](sensing.html) · [Дополнение 23](README-23.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Чтение знака · 0.71

[Модель](sensing.ru.html) · [Доказательство](notes/sensing.ru.html) · [Приёмник](notes/sensing.md) · [Время](notes/observer-time.md) · [Контрпример](notes/signed-tail.md) · [Проверки](tests/check_sensing.py) · [Таблица](data/sensing.csv)

В сферической модели 0.70 решения с противоположным знаком скалярного поля имеют одинаковую геометрию. Для почти максимальной полной вариации на последнем участке падения найдены два режима. В одном разность двух идеальных отсчётов сохраняет знак. В другом есть решения, где при ненулевой вариации одновременно исчезают приращение поля и интеграл одной световой производной с весом r.

Для длительности последней фиксированной доли Q получено κ ln Δτ → −G, где G = (ln N)/2 − (1 − 1/N²)/4, N = 3M > 1. На шкале Q заданный тестовый приёмник отличает знаки по промежуточным показаниям с вычислимой точностью. При фиксированной скорости взаимодействия по собственным часам лучшая точность на этом участке стремится к 50 % даже без шума. Числа на графике относятся к контрольному профилю.

Предполагаются классический вход, доступ к направленной производной, отсутствие ранней записи в приборе и пренебрежимо малое влияние приёмника. Наблюдение заканчивается до гипотетического отскока. Передача в дочернюю вселенную не установлена. Проверка внутренняя с участием ИИ, приоритет открыт.

## Воспроизведение

Для просмотра достаточно браузера с MathML. Для расчётов нужны Python 3.9 или новее, NumPy, SymPy и mpmath. Из корня распакованного архива выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_scales.py
python3 -B tests/check_sensing.py
~~~

Для пересборки графика и статьи в отдельной копии дополнительно нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/sensing.py
node analysis/sign_html.js --sensing
~~~

Таблица даёт точность и границы точности для экспоненциального контрольного профиля. Численные тесты не решают полную систему уравнений эволюции. Предыдущие дополнения 13–23 содержат использованные леммы. Формулировки открытых вопросов в прежних версиях отражают задачи на момент их написания.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-sensing-24', files())
