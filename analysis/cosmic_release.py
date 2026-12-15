"""Standalone HTML/Markdown edition. Reuses earlier notes and interval arithmetic."""
from clock_release import ROOT, checked, save
from formation_release import files as formation


def files():
    data = formation()
    data.pop('SHA256SUMS')
    data['README-07.md'] = data.pop('README.md')
    for key in (
        'notes/cosmic-edge.md', 'notes/cosmic-edge.ru.html',
        'analysis/cosmic_pulse.py', 'analysis/cosmic_samples.py',
        'tests/check_cosmic_pulse.py', 'tests/check_cosmic_geometry.py',
        'tests/check_cosmic_edge.py', 'assets/cosmic-data.js',
        'assets/cosmic.js', 'data/cosmic-pulse.csv',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'cosmic'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/cosmic-edge.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'cosmic'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/cosmic-edge.ru.html#cosmic-10"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Коллапс и пространственноподобная будущая граница · 08

[Модель](cosmic.ru.html) · [English model](cosmic.html) · [Статья](notes/cosmic-edge.ru.html) · [Markdown](notes/cosmic-edge.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Распакуйте архив. HTML и интерактивная модель открываются локально в браузере с поддержкой MathML. Статья написана на русском языке. Включено [дополнение 07](README-07.md) с использованными ранее доказательствами.

## Кратко

- [Условие на потенциал](notes/cosmic-edge.ru.html#cosmic-9). Для указанной постановки с одним каноническим полем получен критерий существования непостоянного следа на связном регулярном участке будущей границы в развитии, где возникает захваченная сфера. Для этого полный потенциал должен иметь положительное плато. В доказательстве условия необходимости симметрия не используется.
- [Первый сигнал](notes/cosmic-edge.ru.html#cosmic-1). На статическом радиусе между вакуумными горизонтами пропадает один член. Для начального профиля шестой степени отклик имеет десятую степень вместо девятой. Для осциллирующих профилей доказана [оценка с весом](notes/cosmic-edge.ru.html#cosmic-6).
- [Три части импульса](notes/cosmic-edge.ru.html#cosmic-8). Приведена точная форма, обнуляющая два момента волны. В [30 решениях](data/cosmic-pulse.csv) проверены степени по ширине, образование ловушки и сходимость сеток до конечного сечения.
- [Измерение](notes/cosmic-edge.ru.html#cosmic-eq-17). Получен предельный коэффициент различимости знака поля при измерении только приращений на одной траектории.

Сигнал уходит с внешнего края волны. Образование дочернего пространства и передача из захваченной области не установлены. Работа проверена внутри проекта с участием ИИ. Внешней рецензии нет. Приоритет не установлен.

## Проверка

Из корня архива с Python 3, NumPy и SymPy. Не применяйте флаг -O.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_cosmic_geometry.py
python3 -B tests/check_cosmic_edge.py
python3 -B tests/check_cosmic_pulse.py
~~~

Для пересчёта в отдельной копии следующими командами можно заменить таблицу и данные модели. Младшие разряды зависят от вычислительной среды.

~~~sh
python3 -B analysis/cosmic_pulse.py
python3 -B analysis/cosmic_samples.py
python3 -B tests/check_cosmic_pulse.py
~~~

Для пересборки HTML из Markdown нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
node analysis/sign_html.js --cosmic
~~~
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-cosmic-08', files())
