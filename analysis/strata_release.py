"""Build the standalone HTML and Markdown supplement, including exact checks."""
from clock_release import ROOT, checked, save

TESTS = 'trace soliton line plane numbers clocks symbol detector expansion memory'.split()
NOTES = 'trace strata rigidity memory'.split()


def files():
    paths = [
        'analysis/phase_strata.py', 'analysis/sign_html.js',
        'assets/mark.svg', 'assets/strata.js', 'assets/strata-samples.js',
        'data/phase-strata.csv', 'data/phase-clocks.csv',
        *['assets/'+name+'.css' for name in ('site','nonlinear','observatory','proof','evidence')],
        *['notes/phase-'+name+'.'+suffix for name in NOTES for suffix in ('md','ru.html')],
        *['tests/check_phase_'+name+'.py' for name in TESTS],
    ]
    data = {name:(ROOT/name).read_bytes() for name in paths}
    for key in ('notes/phase-trace.md','notes/phase-trace.ru.html','analysis/sign_html.js'):
        content = data[key].decode()
        content = content.replace('../clocks.ru.html#theorem50','../strata.ru.html')
        content = content.replace('Модель приёмников','Модель')
        data[key]=content.encode()
    for suffix in ('.ru.html','.html'):
        key='strata'+suffix
        page=(ROOT/key).read_text(encoding='utf-8')
        page=page.replace('<script src="assets/language.js" defer></script>', '')
        page=page.replace('index'+suffix+'#lab','notes/phase-memory.ru.html')
        page=page.replace('← К расчётам','К теореме').replace('← Calculations','Theorem · RU')
        page=page.replace('index'+suffix,'strata'+suffix)
        page=page.replace('← К модели','↑ К началу').replace('← Model','↑ Top')
        page=page.replace('href="materials.zip" download','href="notes/phase-strata.ru.html#strata-9"')
        page=page.replace('Материалы ↓','Проверка расчёта').replace('Materials ↓','Methods · RU')
        data[key]=page.encode()
    data['README.md']="""# Поле на будущей границе и различимость записей · дополнение 04

[Модель по-русски](strata.ru.html) · [English model](strata.html) · [Связанный проект](https://github.com/mrmerovingian/tau-branch)

Для чтения после распаковки достаточно браузера с поддержкой MathML. Внешние публикации открываются по ссылкам.

## Результаты

1. [Чтение затухающего бита](notes/phase-memory.ru.html) · [Markdown](notes/phase-memory.md). Критерий по истории расширения. В одной теории существуют быстро и медленно затухающие решения. Статистический вывод требует двух известных зеркальных записей, измерения со знаком, постоянного шага и независимого нормального шума.
2. [Жёсткость и размер приёмника](notes/phase-rigidity.ru.html) · [Markdown](notes/phase-rigidity.md). Условия единого среднего предела без исключений и оценка для одного измерения на конечном объёме. Сферическая симметрия не требуется.
3. [Точка, прямая и плоскость](notes/phase-strata.ru.html) · [Markdown](notes/phase-strata.md). Три решения полных уравнений Эйнштейна с положительными потенциалами. В примерах конформная метрика ограничена и разрывна на множестве исключений.
4. [Основа из дополнения 03](notes/phase-trace.ru.html) · [Markdown](notes/phase-trace.md). Верхняя оценка меры исключений. Обратная конструкция для произвольного компакта относится только к классу двух неравенств.

Внутренняя математическая проверка при участии ИИ. Внешней рецензии нет. Приоритет не установлен. Передача информации через отскок и существование дочерних вселенных остаются открытыми вопросами.

## Воспроизведение

Из корня распакованного архива проверьте контрольные суммы. Для пересчёта таблиц достаточно Python 3. Для десяти проверок нужны также SymPy и mpmath. Скрипты проверены с SymPy 1.14. Не отключайте проверки assert. Генератор таблиц перезаписывает CSV и данные модели. Для экспериментов используйте копию.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B analysis/phase_strata.py
for file in tests/check_phase_*.py
do
  python3 -B "$file" || exit 1
done
~~~

Символьные вычисления проверяют подстановки, отдельные неравенства и коэффициенты. Рациональные границы в проверке памяти подтверждают минимальные целые размеры двух серий измерений. Проверки других численных таблиц основаны на независимых расчётах. Доказательства компактности, предельных переходов и существования решений приведены в тексте.

Для пересборки HTML из Markdown нужны Node.js, katex 0.16.22 и marked 17.0.5. В готовом HTML скриптов для формул нет.

~~~sh
node analysis/sign_html.js --phase
node analysis/sign_html.js --strata
node analysis/sign_html.js --rigidity
node analysis/sign_html.js --phase-memory
~~~
""".encode()
    return checked(data)


if __name__=='__main__':
    save('conformal-phases-strata-04', files())
