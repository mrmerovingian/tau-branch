# Радарная ширина и изменение скалярного поля · 10

[Модель](../models/geometry/radar.ru.html) · [English model](../models/geometry/radar.html) · [Статья](../notes/radar-limit.ru.html) · [Markdown](../notes/radar-limit.md) · [Дополнение 09](README-09.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Распакуйте архив. Модель и статья открываются локально в браузере с поддержкой MathML. Доказательство на русском языке. Сеть для отображения графиков и формул не требуется.

## Результаты

- [Предельный коэффициент](../notes/radar-limit.ru.html#radar-eq-4) с ограничением на геодезическое растяжение и [без него](../notes/radar-limit.ru.html#radar-eq-5).
- [Критический заряд](../notes/radar-limit.ru.html#radar-7) и [космологический пример для точечного наблюдателя](../notes/radar-limit.ru.html#radar-8).
- [18 осевых профилей](../data/radar-axis.csv) и [216 окон на двух сетках](../data/radar-strip.csv). Для обеих численных серий дано [аналитическое обоснование захвата между узлами](../notes/radar-limit.ru.html#radar-9).

Рассматриваются локальные сферические решения. Размер области задан по времени прохождения света. Разрушение материального тела и перенос через отскок не исследованы этими уравнениями. Рабочая рукопись прошла внутреннюю проверку с участием ИИ. Внешней рецензии нет. Приоритет не установлен.

## Проверка

В корне архива с Python 3, NumPy и SymPy. Нужный модуль интервальной арифметики содержится в tests/check_interior_bound.py.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_radar.py
~~~

Для повторного расчёта и пересборки HTML в отдельной копии нужны также Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
python3 -B analysis/radar.py
node analysis/sign_html.js --radar
~~~
