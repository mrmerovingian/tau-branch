"""Bundle the sign experiment separately from the full site."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo
import re
from package import ROOT, check


def files():
    wanted = [
        'notes/sign-*.md', 'notes/horizon-record.md', 'notes/signs.ru.html',
        'analysis/sign_sweep.py', 'analysis/sign_flow.cpp', 'analysis/sign_html.js',
        'analysis/sign_samples.py', 'tests/check_conformal_sign.py', 'tests/check_sign_*.py',
        'tests/check_horizon_record.py', 'data/sign-*.csv',
        'assets/mark.svg', 'assets/sign-samples.js', 'assets/signs.js',
        *['assets/'+stem+'.css' for stem in ('site','proof','evidence','nonlinear','observatory')],
    ]
    result = {p.relative_to(ROOT).as_posix():p.read_bytes() for pattern in wanted
              for p in ROOT.glob(pattern) if p.is_file()}
    key='notes/horizon-record.md'
    line=result[key].decode().splitlines()[2]
    result[key]=result[key].decode().replace(
        line,'[На сайт](../signs.ru.html) · [С обратным влиянием поля](sign-flow.md) · '
        '[Проверка](../tests/check_horizon_record.py)').encode()
    for name in ('signs.ru.html','signs.html'):
        src=(ROOT/name).read_text(encoding='utf-8')
        src=src.replace('<script src="assets/language.js" defer></script>', '')
        src=re.sub(r'href="endpoints[^"]+"','href="notes/signs.ru.html#linear"',src)
        src=re.sub(r'href="index[^"]+"','href="#data49"',src)
        src=src.replace('href="materials.zip" download','href="notes/signs.ru.html#run"')
        src=src.replace('Материалы ↓','Расчёты и тесты').replace('Materials ↓','Methods and tests')
        src=src.replace('← К расчётам','К графику').replace('← Calculations','Chart')
        result[name]=src.encode()
    result['README.md']="""# Восстановление скалярного импульса · 0.49

[Полный вывод на русском](notes/signs.ru.html) · [Модель](signs.ru.html) · [English model](signs.html)

После распаковки откройте HTML в браузере с поддержкой MathML. Для чтения не нужна сеть.
Математические условия, резкость оценки и ограничения приведены в [тексте теоремы](notes/sign-map.md).
[Инструкция по расчётам](notes/sign-run.md) охватывает сборку, таблицы и тесты.
Сверка SHA256SUMS из корня распакованного архива выполняется командой shasum -a 256 -c SHA256SUMS.

Внутреннее исследование. Внешней рецензии нет. Приоритет не установлен.
Материалы не доказывают передачу через отскок или существование дочерней вселенной.
""".encode()
    check(result)
    assert all(Path(k).suffix.lower() not in {'.pdf','.typ'} for k in result)
    result['SHA256SUMS']=''.join(f'{sha256(b).hexdigest()}  {k}\n' for k,b in sorted(result.items())).encode()
    return result


def main():
    data=files()
    output=ROOT.parent/'tau-signs-0.49.zip'
    with ZipFile(output,'x') as archive:
        for name,body in sorted(data.items()):
            info=ZipInfo('tau-signs/'+name,date_time=(2026,12,14,0,0,0))
            info.external_attr=0o100644<<16
            archive.writestr(info,body,compress_type=ZIP_DEFLATED)
    with ZipFile(output) as archive:
        assert archive.testzip() is None and len(archive.namelist())==len(data)
        assert all(archive.read('tau-signs/'+name)==body for name,body in data.items())
        print(output.name,len(data),'verified files',output.stat().st_size,'bytes')


if __name__ == '__main__':
    main()
