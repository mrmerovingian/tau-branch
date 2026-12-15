"""Standalone local edition of the horizon readout and its cosmological comparison."""
from clock_release import ROOT, checked, save
from strata_release import files as cosmology


def files():
    data = cosmology()
    data.pop('SHA256SUMS')
    data['README-04.md'] = data.pop('README.md')
    for name in (
        'notes/horizon-memory.md', 'notes/horizon-memory.ru.html',
        'analysis/horizon_pair.py', 'analysis/horizon_samples.py',
        'data/horizon-pair.csv', 'data/horizon-grids.csv', 'data/horizon-readout.csv',
        'assets/readout.js', 'assets/readout-samples.js',
        'tests/check_horizon_transport.py', 'tests/check_horizon_pair.py',
        'tests/check_horizon_readout.py',
    ):
        data[name] = (ROOT/name).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'readout'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/horizon-memory.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations','Proof · RU')
        page = page.replace('index'+suffix, 'readout'+suffix)
        page = page.replace('← К модели','↑ К началу').replace('← Model','↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/horizon-memory.ru.html#horizon-10"')
        page = page.replace('Материалы ↓','Проверка расчёта').replace('Materials ↓','Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Конечная масса и различимость скалярного поля у внешнего горизонта · 05

[Модель](readout.ru.html) · [English model](readout.html) · [Доказательство](notes/horizon-memory.ru.html) · [Markdown](notes/horizon-memory.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Для чтения после распаковки откройте HTML в браузере с поддержкой MathML. Графики и данные работают без сети. Математический текст на русском.

## Основные результаты

- [Теоремы 1–3](notes/horizon-memory.ru.html#horizon-1). Для заданного сферического решения с ограниченной массой снаружи один приёмник при всё более позднем старте теряет возможность различать знак известного сигнала. Действуют условия § 1 и § 7. Доказана также реализация гладких хвостов класса H¹ при выборе поперечных данных.
- [Два профиля](notes/horizon-memory.ru.html#horizon-8). Совпадение площади и потока на горизонте допускает разные пределы массы на бесконечности. Изучена регулярность конформной метрики в заданных координатах.
- [Оптимальное движение](notes/horizon-memory.ru.html#horizon-9). Получен точный главный член при конечной серии C. Фиксация общего притока массы не задаёт единого срока потери различимости. При смене длительности источник может оставаться активным после начала измерений.
- [Сопоставление с космологией](README-04.md). Включены тексты, примеры и проверки дополнения 04. Сшивка двух моделей не предполагается.

Внутренняя проверка проведена с участием ИИ. Приоритет и независимая рецензия остаются открытыми. Теоремы не доказывают передачу информации через отскок.

## Проверки

Сначала проверьте SHA-256 из корня распакованного архива. Для вычислений нужны Python 3, NumPy, SymPy и mpmath. Проверки используют уже созданные таблицы. Не отключайте assert.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_horizon_transport.py
python3 -B tests/check_horizon_pair.py
python3 -B tests/check_horizon_readout.py
~~~

Для повторения расчёта в отдельной копии замените таблицы и файл данных модели следующими командами. Последние цифры могут зависеть от вычислительной среды.

~~~sh
python3 -B analysis/horizon_pair.py
python3 -B analysis/horizon_samples.py
~~~

Для пересборки HTML из Markdown нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
node analysis/sign_html.js --horizon-memory
~~~

[Численный метод и литература](notes/horizon-memory.ru.html#horizon-10) · [Сводка сеток](data/horizon-grids.csv) · [Отсчёты](data/horizon-readout.csv)

Расчёт на конечной полосе не заменяет аналитические оценки на бесконечности. Программы проверяют тождества, отдельные границы и воспроизводимость таблиц. Полная формализация доказательства в системе проверки теорем не проводилась.
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-horizon-05', files())
