"""Local standalone edition including the earlier proofs used in §§ 1, 2, 6."""
from clock_release import ROOT, checked, save
from horizon_release import files as horizon


def files():
    data = horizon()
    data.pop('SHA256SUMS')
    data['README-05.md'] = data.pop('README.md')
    for key in (
        'notes/silent-exterior.md', 'notes/silent-exterior.ru.html',
        'analysis/silent_shell.py', 'analysis/silent_limits.py', 'analysis/silent_bounds.py',
        'analysis/silent_samples.py', 'tests/check_silent.py',
        'assets/silent-data.js', 'assets/silent.js',
        *['data/silent-'+part+'.csv' for part in ['shell','slices','echo','limits','bounds']],
    ):
        data[key]=(ROOT/key).read_bytes()
    for suffix in ('.ru.html','.html'):
        key='silent'+suffix
        page=(ROOT/key).read_text(encoding='utf-8')
        page=page.replace('<script src="assets/language.js" defer></script>', '')
        page=page.replace('index'+suffix+'#lab','notes/silent-exterior.ru.html')
        page=page.replace('← К расчётам','Доказательство').replace('← Calculations','Proof · RU')
        page=page.replace('index'+suffix,'silent'+suffix)
        page=page.replace('← К модели','↑ К началу').replace('← Model','↑ Top')
        page=page.replace('href="materials.zip" download','href="notes/silent-exterior.ru.html#silent-10"')
        page=page.replace('Материалы ↓','Проверка расчёта').replace('Materials ↓','Methods · RU')
        data[key]=page.encode()
    data['README.md']="""# Исходящая волна и обратное рассеяние · 06

[Открыть модель](silent.ru.html) · [English model](silent.html) · [Доказательство](notes/silent-exterior.ru.html) · [Markdown](notes/silent-exterior.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Распакуйте архив и откройте HTML в браузере с поддержкой MathML. Локальные графики и формулы работают без сети. Математический текст написан по-русски. Включены использованные доказательства из [дополнения 05](README-05.md) и [космологическая модель](README-04.md).

## Результаты и ограничения

1. [Позднее чтение](notes/silent-exterior.ru.html#silent-4). Для фиксированного компактного импульса вычислен коэффициент убывания оптимальной суммы квадратов поля. При ограничении скорости на всём пути изменяется показатель степени.
2. [Обратное рассеяние](notes/silent-exterior.ru.html#silent-7). При увеличении начальной ширины оболочки N масса, вернувшаяся за её внутреннюю границу, имеет порядок 1/N². Выведены предельный коэффициент и границы для сигнала. Через сам горизонт может пройти только часть этой массы.
3. [Прямой импульс](notes/silent-exterior.ru.html#silent-8). При фиксированной полной массе и увеличении N измеримый сигнал сохраняется в уходящей оболочке. Границы предельного оптимума вычислены с контролем округления.
4. [Два приёмника](notes/silent-exterior.ru.html#silent-10). Прямое и рассеянное поля сравниваются при одинаковом числе отсчётов, в разных местах и в разные интервалы. Ограниченная сетка служит проверкой формул.

Чёрная дыра и внешняя волна заданы изначально. Исследование не доказывает переноса через отскок. Работа проверена внутри проекта с участием ИИ. Независимая рецензия и проверка приоритета остаются открытыми.

## Воспроизведение

В корне распакованного архива проверьте суммы SHA-256. Для скриптов нужны Python 3, NumPy и SymPy. Не отключайте assert.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_silent.py
~~~

Для повторного вычисления в отдельной копии выполните следующие команды. Они заменяют таблицы и данные модели. Итоговые десятичные разряды могут различаться в разных вычислительных средах.

~~~sh
python3 -B analysis/silent_shell.py
python3 -B analysis/silent_limits.py
python3 -B analysis/silent_bounds.py
python3 -B analysis/silent_samples.py
python3 -B tests/check_silent.py
~~~

Для пересборки HTML достаточно Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
node analysis/sign_html.js --silent
~~~

[Шесть решений](data/silent-shell.csv) · [Эхо](data/silent-echo.csv) · [Сечения](data/silent-slices.csv) · [Коэффициенты](data/silent-limits.csv) · [Контроль оптимума](data/silent-bounds.csv)
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-silent-06',files())
