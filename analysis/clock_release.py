"""Offline local editions of the two clock experiments and phase trace note."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from package import ROOT, check
from sign_release import files as sign_files

NOTES = 'split shadow threshold limit map orbits volterra sampling run literature'.split()
TESTS = 'split shadow limit orbits volterra sampling linear tracks'.split()


def checked(data):
    check(data)
    if any(Path(k).suffix.lower() in {'.pdf','.typ'} for k in data):
        raise ValueError('Unexpected print edition')
    data['SHA256SUMS'] = ''.join(f'{sha256(v).hexdigest()}  {k}\n'
                                 for k,v in sorted(data.items())).encode()
    return data


def clocks():
    data=sign_files()
    data.pop('SHA256SUMS')
    for name in ['notes/clocks.ru.html','analysis/clock_sweep.py','analysis/clock_flow.cpp',
                 'analysis/clock_samples.py','assets/clocks.js','assets/clock-samples.js',
                 'data/clock-grids.csv','data/clock-tracks.csv','notes/phase-trace.md',
                 'notes/phase-trace.ru.html','tests/check_phase_trace.py',
                 *[f'notes/clock-{key}.md' for key in NOTES],
                 *[f'tests/check_clock_{key}.py' for key in TESTS]]:
        data[name]=(ROOT/name).read_bytes()
    for suffix in ('.ru.html','.html'):
        name='clocks'+suffix
        page=(ROOT/name).read_text(encoding='utf-8')
        page=page.replace('<script src="assets/language.js" defer></script>', '')
        page=page.replace('index'+suffix+'#lab','notes/clocks.ru.html#run')
        page=page.replace('index'+suffix,'signs'+suffix)
        page=page.replace('href="materials.zip" download','href="notes/clocks.ru.html#run"')
        page=page.replace('Материалы ↓','Проверка расчёта').replace('Materials ↓','Methods · RU')
        data[name]=page.encode()
    data['README.md']="""# Видимость сигнала по собственным часам · 0.50

[Модель](clocks.ru.html) · [English](clocks.html) · [Доказательства](notes/clocks.ru.html) · [След на границе](notes/phase-trace.ru.html)

После распаковки откройте HTML в браузере с поддержкой MathML. Сеть для чтения не нужна.
[Метод](notes/clock-run.md) описывает C++17, сетки и исходные данные. Внутренняя проверка
не заменяет внешнюю рецензию. Приоритет и перенос информации через отскок не установлены.

Для проверки архива из его корня выполните shasum -a 256 -c SHA256SUMS.
Для расчётов нужны Python 3 с NumPy, SymPy и mpmath, а также компилятор C++17 для повторения сеток.

~~~sh
python3 -B analysis/clock_sweep.py
python3 -B analysis/clock_samples.py
for file in tests/check_clock_*.py tests/check_phase_trace.py
do
  python3 -B "$file" || exit 1
done
~~~

В HTML уже есть все формулы. Для пересборки из Markdown нужны Node.js, katex 0.16.22 и marked 17.0.5.

~~~sh
node analysis/sign_html.js --clocks
node analysis/sign_html.js --phase
~~~
""".encode()
    return checked(data)


def phase():
    data={}
    for ext in ('md','ru.html'):
        name='notes/phase-trace.'+ext
        content=(ROOT/name).read_text(encoding='utf-8')
        content=content.replace('../clocks.ru.html#theorem50','../README.md')
        content=content.replace('← Интерактивная модель','← К материалам').replace('Модель приёмников','К материалам')
        data[name]=content.encode()
    data['tests/check_phase_trace.py']=(ROOT/'tests/check_phase_trace.py').read_bytes()
    data['README.md']="""# Исключительные множества на конформной границе · дополнение 03

[Статья в HTML](notes/phase-trace.ru.html) · [Markdown](notes/phase-trace.md) · [Код проверки](tests/check_phase_trace.py)

Текст самодостаточен. Проверка примера в § 7 требует Python 3 и SymPy.
Из корня архива выполните python3 -B tests/check_phase_trace.py.
Контрольные суммы проверяются командой shasum -a 256 -c SHA256SUMS.

Внешней научной рецензии нет. Резкость для полной системы Эйнштейна со скалярным полем остаётся открытой.
Связанный проект [Ветвь τ](https://github.com/mrmerovingian/tau-branch).
""".encode()
    return checked(data)


def save(stem,data):
    target=ROOT.parent/(stem+'.zip')
    with ZipFile(target,'x') as archive:
        for key,content in sorted(data.items()):
            info=ZipInfo(stem+'/'+key,date_time=(2026,12,14,0,0,0))
            info.external_attr=0o100644<<16
            archive.writestr(info,content,compress_type=ZIP_DEFLATED)
    with ZipFile(target) as archive:
        assert archive.testzip() is None and len(archive.namelist())==len(data)
        assert all(archive.read(stem+'/'+k)==v for k,v in data.items())
    print(stem,len(data),'files,',target.stat().st_size,'bytes')


if __name__=='__main__':
    for title,bundle in [('tau-clocks-0.50',clocks()),('conformal-phases-trace-03',phase())]:
        save(title,bundle)
