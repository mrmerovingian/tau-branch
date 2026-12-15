# Verification · Воспроизведение

[English overview](README.md) · [Русская версия](README.ru.md) · [Session counters](data/session.json)

## R2 · Nonlinear evolution / Нелинейная эволюция · 0.82

[Proof](experiment/nonlinear/README.md) · [Доказательство](experiment/nonlinear/README.ru.md) · [Local protocol](experiment/nonlinear/protocol.md) · [First failure](experiment/nonlinear/first/errors.txt) · [Revised diagnostic](experiment/nonlinear/diagnostics-update.txt)

Use Python 3.10+, a C++17 compiler (default clang++, override CXX) and NumPy for the spectral solver. The original run used Python 3.14.8, Apple clang 21.0.0 and NumPy 2.5.5 on arm64. No random inputs. Run from the repository root. The first two commands check archived results, the next two recompute with no change to the archive.

~~~sh
python3 -B experiment/nonlinear/run.py --check
python3 -B experiment/nonlinear/enclose.py
python3 -B experiment/nonlinear/run.py
python3 -B experiment/nonlinear/spectral.py experiment/stability/certificates.csv
~~~

For the interactive plot and formulas run `python3 -B experiment/nonlinear/render.py` with mistune 3.4.0 and latex2mathml 3.81.1 before `python3 -B analysis/edition.py`. The site uses local files only.

Первые две команды проверяют сохранённые результаты и интервалы. Следующие две повторяют расчёт Лобатто и спектральную проверку. Исходные данные специально подобраны для восстановления луча. Численные тесты дополняют аналитическое доказательство. В статистику основного сеанса дополнение не входит.

## R2 · Profile stability / Устойчивость профиля · 15 December 2026

[Proof](experiment/stability/README.md) · [Доказательство](experiment/stability/README.ru.md) · [Protocol](experiment/stability/protocol.md) · [Intervals](experiment/stability/certificates.csv)

Run from the repository root. The first check uses the Python standard library. The second uses mpmath 1.3.0. To rebuild the two local MathML pages use `python3 -B experiment/stability/render.py` with mistune 3.4.0 and latex2mathml 3.81.1 before building the edition.

~~~sh
python3 -B experiment/stability/check.py
python3 -B experiment/stability/crosscheck.py
~~~

Проверки относятся к примерам на одном луче. Строгость численных интервалов основана на арифметике с округлением наружу. Матричные экспоненты дают дополнительное численное сравнение. В счётчики основного сеанса это дополнение не входит.

## Edition 0.81 · 15 December 2026

[Sources](sources.html) · [Источники](sources.ru.html) · [Applications](index.html#applications) · [Как возник вопрос](index.ru.html#route) · [Session counters](data/metrics.json)

The main session used GPT-6.3 Astra with Ultra reasoning effort. Local numerical work ran on a MacBook Pro with Apple M5, 10 CPU cores, 16 GB of memory and macOS 27.0.1. Hardware details refer to the local solver. At 03:52:21 UTC the three direct child threads and the main thread together recorded 2,659,986,682 processed tokens. The four counters include cached input and repeated context. They measure neither unique words nor research quality. The 17 cumulative points use the last recorded usage at each two-hour cut and at the final snapshot. The last interval is shorter. Times are shown to the second. Main-thread samples remain under `points`, all-thread samples under `combined_points`. The fourth goal entry covers the release readiness check, including the laboratory rehearsal. No goal count enters the thread totals. Publication and deployment checks after this cut are outside the snapshot.

В журнале указаны только агрегаты основного чата и трёх его субагентов. Сумма включает повторные чтения. Время сессии включает перерывы, вычислительные потоки решателя могут работать параллельно. Индекс объединяет явные внешние ссылки из файлов HTML, Markdown, Typst и полных полей URL в таблицах CSV и JSON данных и эксперимента. Переходы на разные страницы одной статьи сохранены отдельно. Внутренние пути и структура ссылок проверяются при сборке. Доступность всех внешних сайтов и научная приоритетность не установлены.

## Edition 0.80 · 15 December 2026

[Short proof](r2.html) · [Краткий вывод](r2.ru.html) · [Charts](index.html#numbers) · [Срезы](data/metrics.json) · [Laboratory plan](experiment/lab/bench.md)

### Release checks · Проверка перед публикацией

The 0.80 chart covered the main conversation from 13 December at 19:06:55 UTC to 15 December at 03:14:25 UTC. The 17 cumulative observations use the latest recorded chat counter at two-hour intervals plus the last available sample at the cutoff. Lines connect samples. The final interval is shorter than the others. Cached input is included in total input. The original three goal counters cover specific active intervals. They cannot be added to chat usage. Time includes breaks. Output tokens, follow-up calls and CPU seconds measure different quantities. The archived 0.78 PDFs retain the original cutoff.

Проверены контрольные суммы 11 рукописей, рациональные интервалы, тождества SymPy и ответы Z3. На Python 3.9.6 контрольная таблица A5 совпала побайтно. На Python 3.14.8 расхождения были только в строках flat_scalar. Максимальная абсолютная разность напечатанных значений около 10⁻¹⁴, знаки и порядок сходимости сохранились. В основной серии исходный отбор оставил 35 857 случаев. Более строгая проверка на дополнительной сетке оставила бы 35 856. Этот результат и отдельно уточнённый случай № 81837 отражены в разделе критики. Девять дополнительных блоков содержат 294 912 строк, 42 147 конфигураций прошли отбор.

The solver logs were reanalysed without rerunning every historical simulation. Run `python3 -B experiment/lab/dry_run.py` for the [synthetic rehearsal](experiment/lab/synthetic.json). This checks the scoring routine, erroneous input, 128 parameter corners by direct integration and three Gaussian controls of 200,000 trials each. An independent laboratory must first calibrate the device, substantiate the noise assumptions and record the 32 pairs. No hardware data enter these checks.

Для интерфейса выполнены [проверки тем](tests/themes.cjs) в 12 сочетаниях языка и ширины от 320 до 1440 пикселей. Проверены сохранение выбора, управление с клавиатуры, график статистики и ограничение анимации. [Проверка структуры Pages](tests/pages.cjs) использует только локальные ответы на пути /tau-branch/ и охватывает 224 адреса моделей. Это имитация пути размещения до публикации. Архивные статьи, исходный макет и самостоятельное издание о конформной границе сохраняют свою вёрстку.

~~~sh
node tests/themes.cjs
node tests/pages.cjs
python3 -B experiment/lab/dry_run.py
~~~

[Review](experiment/referee/README.md) · [Проверка критики](experiment/referee/README.ru.md) · [Protocol](experiment/referee/protocol.md) · [Log](experiment/referee/reports/run.json)

Run `python3 -B experiment/referee/verify.py` from the project root. With NumPy and the raw supplement also run `python3 -B experiment/referee/code/crosscheck.py`. The primary archive contains the full site, code and summaries. The nine compressed blocks are in a separate stress-data.zip in the repository root. Place this file alongside the extracted index.html for automatic detection by the checks. Rebuild the supplement with `python3 -B analysis/supplement.py PATH_TO_ORIGINAL_RAW_FOLDER` using the original logged blocks. The data archive is excluded from materials.zip so each file stays below 100 MiB. The regular offline site runs without it.

В основном архиве есть весь код, сайт и сводки. Для сверки всех 294 912 строк положите дополнительный stress-data.zip в корень распакованной папки. Журналы и таблицы хранят результаты повторной проверки, в том числе прежние расхождения до уточнения. Применявшиеся методы частично опираются на общий код. Статистика этапа 0.79 сохраняется отдельно.

### Review status · Статус проверки

The alternative threshold derivation and second scoring method are internal cross-checks. External replication, peer review and scientific priority are open. The goal counter for the critical review recorded 11 min 52 s and 106,048 tokens. This is a separate interval, not a complete transcript count. Do not add goal counters, chat tokens and CPU time.

Второй вывод и второй способ подсчёта проверены в рамках одной системы ИИ. Внешнего воспроизведения и рецензии нет. Счётчик отдельной цели критической проверки зарегистрировал 11 мин 52 с и 106 048 токенов. Это статистика интервала действия цели. Полная статистика всех этапов неизвестна.

## Edition 0.79 · 15 December 2026

[Methods and commands](experiment/README.md) · [Методика и команды](experiment/README.ru.md) · [Run checks](experiment/verify.py) · [Interactive tests](tests/experiment.cjs)

Run `python3 -B experiment/verify.py` with Python ≥ 3.10 to check the stored simulation logs, CSV tables, acceptance counts, signs, radius margins and plotted values. Run `node tests/experiment.cjs` with the Playwright setup below to test the offline presentation in eight viewport and language combinations. The landing page uses the numerical radius along a single ray. Revolution about the plotted axis is a visualization convention. The 0.78 books and original counters below retain their historical scope.

Локальный протокол предшествует основной серии. Дополнительные серии с приращениями, изменёнными начальными направлениями и подобранными профилями относятся к последующему анализу. Полный перечень команд и журналов дан в методике. На этапе проверки доказательств и поиска литературы отдельный счётчик цели зарегистрировал 19 мин 35 с и 741 713 токенов. Для новых симуляций сохранены журналы запусков. Итоговый счётчик токенов за все этапы отсутствует.

## Scope of 0.78

This is a local pre-review edition. The main goal counter and main thread totals were recorded at the research pause on 15 December 2026 at 01:09:34 UTC, before final editing. The goal had been created on 13 December at 22:56:12 UTC. The interval in the case study runs from the earliest recorded session event, 13 December at 19:06:55 UTC. Reused task calls do not imply independent authors or completed reviews. The public files contain aggregate counters. No transcript, credentials or unrelated project data is included. Version 0.79 gives general CPU and compiler information for reproduction.

The two manuals contain parallel essays. One PDF page per item is linked from the [atlas](atlas.html). Keys, order and titles are in [guide.json](data/guide.json). Essay text, the selected expression and its interpretation are in [essays.json](data/essays.json). The case narrative and review questions are in [experiment.json](data/experiment.json). Each page cites its own local inputs. Formulas use the conventions of that page. The original 0.78 landing-page surface was a schematic.

The release consolidates the actual working tree through 0.74, the article and distinct research supplements through 0.77, and the mass and density drafts of 0.78. Repeated copies of previous releases, machine-specific caches and intermediate output are omitted. The two original inputs are in [origins](origins/THEORY.md). Historical notes reflect earlier conventions. See [HISTORY](HISTORY.md) for the evolution of the models. Earlier versions of the core and focusing calculations have distinct names to avoid collisions.

## Рамки проверки 0.78

Счётчики зафиксированы на паузе исследовательской цели. Время сессии учитывает и перерывы. Показатель активности цели не измеряет процессорное время. Учёт работы всех агентов без повторного подсчёта по этим двум счётчикам невозможен. После паузы выполнялись редактура, сборка и техническая проверка.

В сборку входят 19 целевых проверок Python и 49 тестов JavaScript, которые выполнялись при подготовке этой редакции. В репозитории также есть исторические сценарии. Полный повтор всех астрофизических загрузок и всех исследовательских серий не выполнялся. Проверки алгебры, сеток и отдельных примеров не подтверждают весь аналитический переход, глобальную сшивку, независимость предельных областей или новизну.

В [работе о массе](notes/threshold.ru.html) различаются необходимое условие и пример приближения к грани. В [черновике о плотности](notes/density-bound.md) и [варианте с двумя потоками](notes/dust-bound.md) используется иной контроль начальных данных. Обе рукописи требуют независимого разбора. В [статье о фазах](conformal-phases/README.ru.md) существенны уравнения, условия разделяющей полосы и регулярность конформного продолжения.

## Reproducibility

The snapshot uses Python 3.14.8, NumPy 2.5.5, SymPy 1.14.0, mpmath 1.3.0, ReportLab 5.1.3 and Node.js 24.22.3. Use the root of a clean copy. The HTML runs locally. Building the new PDF guides uses Arial Unicode, Arial Bold and Georgia in the macOS Supplemental fonts directory or the directory specified by BRANCH_FONTS. No local fonts are distributed separately. The already compiled Russian mathematical documents use MathML. The optional rebuild of the last manuscript uses KaTeX 0.16.22 and marked 17.0.5.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B tests/check_edition.py
python3 -B tests/review_suite.py
node --test tests/*.test.js
python3 -B analysis/package.py --check
~~~

To check every model offline, [tests/browser.cjs](tests/browser.cjs) uses Playwright with Chromium or a compatible browser selected with BRANCH_BROWSER. Run `node tests/browser.cjs` from the project root. The check opens the 112 model pages in both languages and exercises navigation, search, language switching and the mass control. It does not exercise every control on every model.

The following commands rebuild derived files in a working copy. The original independent article retains its [separate toolchain](conformal-phases/requirements.txt). The general package script preserves the numerical inputs as stored. Recreating historical chart assets is a separate operation in [rebuild_assets.py](analysis/rebuild_assets.py). The offline ZIP replaces self-download links with local navigation to avoid including a copy of itself. Each distribution has its own SHA-256 manifest.

~~~sh
python3 -B analysis/mass_threshold.py
node analysis/sign_html.js --threshold
python3 -B analysis/guide_pdf.py
python3 -B analysis/edition.py
python3 -B analysis/package.py
~~~

For an independent critical reading, start with the [radius bound](notes/affine.md), [conditions for the initial mass](notes/mass.md), [mass checks](notes/mass-check.md) and [references](notes/affine-check.md). For comparison, see Hayward on [spherical gravitational energy](https://arxiv.org/abs/gr-qc/9408002) and Hayward, Shiromizu and Nakao on [horizon area](https://arxiv.org/abs/gr-qc/9309004). The first definition includes all sources. The mass used for the threshold subtracts the cosmological term. The second result concerns specific horizons.
