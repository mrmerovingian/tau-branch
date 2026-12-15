"""Build the local version of supplement 17 without print files."""
from clock_release import ROOT, checked, save
from sharp_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-16.md'] = data.pop('README.md')
    for key in (
        'notes/dual.md', 'notes/dual.ru.html', 'notes/dual-cert.md',
        'notes/dual-cert.ru.html', 'notes/dual-ext.md', 'notes/dual-ext.ru.html',
        'tests/check_dual.py', 'tests/check_dual_cert.py', 'tests/check_dual_ext.py',
        'analysis/dual.py', 'analysis/coefficient.py', 'analysis/sign_html.js',
        'data/dual.csv', 'assets/dual.js', 'assets/dual-data.js',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'dual'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/dual.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'dual'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/dual.ru.html#dual-16"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Два начальных потока · дополнение 17

[English model](dual.html) · [Дополнение 16](README-16.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Концентрация энергии при коллапсе · 0.64

[Модель](dual.ru.html) · [Доказательство](notes/dual.ru.html) · [Численные границы](notes/dual-cert.ru.html) · [Единственность](notes/dual-ext.ru.html) · [Markdown](notes/dual.md) · [Данные](data/dual.csv)

Для сферической системы Эйнштейна с безмассовым скаляром при Λ = 0 снято условие нулевого начального поля. Вариация измеряется на радиальной времениподобной геодезической в захваченной области от r = 1 до ρ. При фиксированных массе ADM и собственной энергии E, для M = 1 и ρ = ½ ведущий коэффициент супремума при √E (ln b)¹⁄⁴ лежит между 4,25605 и 4,25607. Ограничение b на приливы действует на всём отрезке и стремится к бесконечности.

При приближении к максимуму около 18,37 % собственной энергии концентрируется около начального радиуса 0,8693. Доля входящей компоненты во всей начальной энергии составляет около 79,81 %. Если на всех начальных сферах 1 − 2m/r ≥ κ, полный коэффициент сохраняется тогда и только тогда, когда κ ln b → 0. Рукопись прошла внутреннюю проверку с участием ИИ. Внешней рецензии нет. Отскок и передача бита не доказаны.

## Проверка

Статьи доступны в HTML с MathML и в Markdown. Для проверки из корня архива нужны Python 3, NumPy, SymPy и mpmath.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_dual.py
python3 -B tests/check_dual_cert.py
python3 -B tests/check_dual_ext.py
~~~

Для пересборки модели и трёх статей в отдельной копии нужны также Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/dual.py
node analysis/sign_html.js --dual
node analysis/sign_html.js --dual-cert
node analysis/sign_html.js --dual-ext
~~~

Численные сертификаты проверяют явно заданные неравенства. Аналитическая часть зависит от лемм дополнений 13–16. Машинной формализации доказательства нет. Граница (49) может быть не оптимальной.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-dual-17', files())
