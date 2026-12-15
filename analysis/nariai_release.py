"""Standalone HTML/Markdown edition. Reuses earlier notes and interval arithmetic."""
from clock_release import ROOT, checked, save
from origin_release import files as origin


def files():
    data = origin()
    data.pop('SHA256SUMS')
    data['README-11.md'] = data.pop('README.md')
    for key in (
        'notes/nariai-energy.md', 'notes/nariai-energy.ru.html',
        'analysis/nariai.py', 'tests/check_nariai.py',
        'assets/nariai-data.js', 'assets/nariai.js',
        'data/nariai-critical.csv', 'tests/check_collapse_cost.py',
        'notes/fixed-mass-draft.md', 'notes/fixed-mass-draft.ru.html',
        'notes/boosted-shell-draft.md', 'notes/boosted-shell-draft.ru.html',
    ):
        data[key] = (ROOT/key).read_bytes()
    for suffix in ('.ru.html', '.html'):
        key = 'nariai'+suffix
        page = (ROOT/key).read_text(encoding='utf-8')
        page = page.replace('<a href="finite'+suffix+'" class="next60">'+('Порог энергии' if suffix=='.ru.html' else 'Energy threshold')+'</a>', '')
        page = page.replace('<script src="assets/language.js" defer></script>', '')
        page = page.replace('index'+suffix+'#lab', 'notes/nariai-energy.ru.html')
        page = page.replace('← К расчётам', 'Доказательство').replace('← Calculations', 'Proof · RU')
        page = page.replace('index'+suffix, 'nariai'+suffix)
        page = page.replace('← К модели', '↑ К началу').replace('← Model', '↑ Top')
        page = page.replace('href="materials.zip" download', 'href="notes/nariai-energy.ru.html#nariai-8"')
        page = page.replace('Материалы ↓', 'Проверка расчёта').replace('Materials ↓', 'Methods · RU')
        data[key] = page.encode()
    data['README.md'] = """# Начальная энергия и рост поля · 12

[Модель](nariai.ru.html) · [English model](nariai.html) · [Статья](notes/nariai-energy.ru.html) · [Markdown](notes/nariai-energy.md) · [Дополнение 11](README-11.md) · [Основной проект](https://github.com/mrmerovingian/tau-branch)

Распакуйте архив. Для чтения достаточно браузера с поддержкой MathML. Формулы и графики открываются без сети.

## Что проверялось

Вблизи сжимающегося решения Нариаи при Λ > 0 найдена [строгая нижняя грань](notes/nariai-energy.ru.html#nariai-eq-3) интеграла начальной энергии вещества для указанного класса срезов. Построено семейство, в котором энергия стремится к этой грани, а последующая вариация поля и пиковые приливы расходятся. [Постоянная поправка](notes/nariai-energy.ru.html#nariai-eq-6) получена для этого семейства.

Два отдельных черновика относятся к Λ = 0.

- [При фиксированной массе](notes/fixed-mass-draft.ru.html) изучена цена достижения предельного коэффициента из дополнения 11. Само ограничение вариации при заданных массе и энергии рассмотрено в дополнении 13.
- [При растущей массе](notes/boosted-shell-draft.ru.html) рассмотрен пример с ограниченной собственной энергией на наклонном срезе.

Теоремы относятся к классическому сферическому коллапсу. Передача информации через отскок не доказана. Проведена внутренняя проверка с участием ИИ. Внешней рецензии нет, приоритет не установлен.

## Воспроизведение

В корне распакованного архива с Python 3, NumPy, SymPy и mpmath выполните

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_nariai.py
python3 -B tests/check_collapse_cost.py
~~~

Первый тест проверяет тождества, предельные константы, сетки и согласие двух способов интегрирования. Второй проверяет отдельные тождества обоих черновиков и приближение полудлины светового конуса к её асимптотике. Аналитические доказательства находятся в текстах.

Для пересчёта [таблицы](data/nariai-critical.csv) и сборки HTML в отдельной копии с Node.js, katex 0.16.22 и marked 17.0.5 выполните

~~~sh
python3 -B analysis/nariai.py
node analysis/sign_html.js --nariai
node analysis/sign_html.js --fixed-mass
node analysis/sign_html.js --boosted-shell
~~~
""".encode()
    return checked(data)


if __name__ == '__main__':
    save('conformal-phases-nariai-12', files())
