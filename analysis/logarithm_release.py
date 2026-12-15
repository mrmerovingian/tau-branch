"""Build supplement 22 with both local models and analytical dependencies."""
from clock_release import ROOT, checked, save
from oscillations_release import files as previous


def files():
    data = previous()
    data.pop('SHA256SUMS')
    data['README-21.md'] = data.pop('README.md')
    for key in (
        'notes/logarithm.md', 'notes/log-profile.md', 'notes/logarithm.ru.html',
        'analysis/logarithm.py', 'analysis/sign_html.js', 'tests/check_logarithm.py',
        'assets/logarithm.js', 'assets/logarithm-data.js', 'data/logarithm.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        earlier = 'oscillations'+suffix
        lines = (ROOT/earlier).read_text(encoding='utf-8').splitlines()
        i = next(j for j,line in enumerate(lines) if 'id="revision68"' in line)
        anchor = lines[i-1]
        assert data[earlier].decode().count(anchor) == 1
        data[earlier] = data[earlier].decode().replace(anchor, anchor+'\n'+lines[i]).encode()
        key = 'logarithm'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = '\n'.join(line for line in page.split('\n') if 'id="revision69"' not in line)
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/logarithm.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'logarithm'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/logarithm.ru.html#logarithm-6"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Сближение горизонтов · дополнение 22

[English model](logarithm.html) · [Дополнение 21](README-21.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

## Сближение горизонтов · 0.69

[Модель](logarithm.ru.html) · [Доказательство](notes/logarithm.ru.html) · [Основная оценка](notes/logarithm.md) · [Достижимость](notes/log-profile.md) · [Проверки](tests/check_logarithm.py) · [Таблица](data/logarithm.csv)

На плато при сближении вакуумных горизонтов Коттлера логарифмическая потеря неизбежна даже после оптимизации начальных данных. Для супремума S полной вариации поля при падении от радиуса 1 до ρ положим J = ρ²√κ S²/E, где E — собственная энергия на начальном срезе, κ — зазор до захвата и N = 3M. Предельное значение равно A(N) = 2(N + ρ − 2ρ² + 2ρ ln ρ).

При ε = 1 − 9M²Λ ∼ 3κ на допустимых последовательностях разность A(N) − J после деления на √κ ln(1/κ) стремится к положительной постоянной. Для N = 2, ρ = ½ и E = ¼ её значение приблизительно равно 4,486891. Коэффициент следующего порядка √κ пока неизвестен.

Условия включают сферическую симметрию, безмассовое скалярное поле и достаточно слабое ограничение приливов. Рукопись проверена внутри проекта с участием ИИ. Независимая рецензия и научный приоритет не установлены. Вывод не доказывает отскок или передачу информации в другую вселенную.

## Воспроизведение

Для просмотра достаточно браузера с MathML. Для расчётов нужны Python 3.9 или новее, NumPy, SymPy и mpmath. Из корня распакованного архива выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_oscillations.py
python3 -B tests/check_logarithm.py
~~~

Для пересборки графика и статьи в отдельной копии дополнительно нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/logarithm.py
node analysis/sign_html.js --logarithm
~~~

Таблица содержит два явных члена асимптотического разложения. Модель не вычисляет супремум при конечном зазоре. Численные тесты не решают полную систему уравнений эволюции. Предыдущие дополнения 13–21 содержат использованные леммы. Формулировки открытых вопросов в прежних версиях отражают задачи на момент их написания.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-logarithm-22', files())
