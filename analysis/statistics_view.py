"""Render the aggregate chat counters and measured solver time, entirely offline."""
import csv
import json
from datetime import datetime

def statistics(root,t,ref,book):
    def read(name):
        return json.loads((root/name).read_text())
    def time(value):
        return datetime.fromisoformat(value.replace('Z','+00:00'))
    def number(n):
        return f'{n:,}'.replace(',',t(' ',','))
    def fmt(n,places=2):
        return f'{n:.{places}f}'.replace('.',t(',','.'))
    def clock(n):
        return f'{n//3600:02}:{n//60%60:02}:{n%60:02}'
    def links(*pairs):
        return '<div class="links">'+''.join(ref(*p) for p in pairs)+'</div>'
    def metric(n,k):
        return f'<div><strong>{n}</strong><span>{k}</span></div>'
    log=read('data/metrics.json')
    first=time(log['first_record_utc'])
    samples=log['combined_points']
    last=samples[-1]
    span=int((time(last['utc'])-first).total_seconds())
    fraction=100*last['cached_input_tokens']/last['total_tokens']
    unique=last['input_tokens']-last['cached_input_tokens']
    def stamp(moment):
        return moment.strftime(t('%d.%m · %H:%M:%S','%d %b · %H:%M:%S'))
    fields=[('output_tokens',t('Выход','Output')),('new_input',t('Вход без кэша','Fresh input')),
            ('cached_input_tokens',t('Кэш','Cache')),('followup_task_calls',t('Поручения','Follow-ups'))]
    trend=''
    for i,s in enumerate(samples):
        dt=time(s['utc'])
        x=(dt-first).total_seconds()/span
        values=[s[k] if k!='new_input' else s['input_tokens']-s['cached_input_tokens'] for k,_ in fields]
        trend+=f'<span data-fraction="{x:.8f}" data-stamp="{stamp(dt)}" data-counts="{",".join(map(str,values))}"></span>'
    switches=''.join(f'<button type="button" data-series="{i}" aria-pressed="{str(i==0).lower()}">{name}</button>' for i,(k,name) in enumerate(fields))
    axis=''.join('<span>'+dt.strftime('%d · %H:%M')+'</span>' for dt in [first,time(samples[7]['utc']),time(last['utc'])])
    rows=''.join(f'<tr><th scope="row">{g["stage"]}</th><td>{clock(g["active_seconds"])}</td><td>{number(g["tokens_used"])}</td></tr>' for g in log['goals'])
    contributors=[log['points'][-1],*log['subagents']]
    participants=''
    for i,person in enumerate(contributors):
        caption=(t('Агент ','Agent ')+str(i)) if i else t('Основной чат','Main thread')
        share=100*person['total_tokens']/last['total_tokens']
        participants+=f'<div class="usage-row"><span>{caption}</span><div class="track"><i style="width:{share:.4f}%"></i></div><b>{number(person["total_tokens"])}</b><span>{fmt(share,1)}%</span></div>'
    result=f"""
<section class="feature ledger" id="numbers">
<div class="ledger-heading"><div class="label">08 / {t('Статистика','Statistics')}</div>
<h2>{t('Исследование в цифрах','The study in numbers')}</h2>
<p class="micro">13–15 {t('декабря','December')} 2026 · UTC</p></div>
<div class="readings">
{metric(clock(span),t('Время с начала чата, включая перерывы','Elapsed time, including breaks'))}
{metric(number(last['output_tokens']),t('Выходных токенов за сессию','Session output tokens'))}
{metric(log['spawn_agent_calls'],t('Субагента одной модели','Subagents in one AI system'))}
{metric(last['followup_task_calls'],t('Повторных поручений','Follow-up task calls'))}</div>
<div class="ledger-grid">
<div class="trend graph-card">
<div class="series" role="group" aria-label="{t('Показатель','Metric')}">{switches}</div>
<div class="trace-label"><strong id="traceCount">{number(last['output_tokens'])}</strong><span id="traceStamp">{stamp(time(last['utc']))}</span></div>
<div class="trace" role="group" aria-label="{t('Накопительный итог с начала чата','Cumulative since the start of the chat')}">
<div hidden id="samples">{trend}</div>
<svg aria-hidden="true" viewBox="0 0 800 180" preserveAspectRatio="none">
<defs><linearGradient id="wash" x1="0" y1="0" x2="0" y2="1"><stop stop-color="currentColor" stop-opacity=".21"/><stop offset="1" stop-color="currentColor" stop-opacity="0"/></linearGradient></defs>
<path id="fillTrace" fill="url(#wash)"/><path id="lineTrace" stroke="currentColor" stroke-width="2" vector-effect="non-scaling-stroke" fill="none" pathLength="1"/>
</svg><div class="trace-guide"><i></i></div>
<input type="range" aria-label="{t('Срез по времени','Time sample')}" id="traceTime" min="0" max="{len(samples)-1}" value="{len(samples)-1}"></div>
<div class="trace-axis">{axis}</div>
<p class="micro">{t('Итог с начала чата. Выберите точку на графике или используйте стрелки.','Cumulative totals. Select a point or use the arrow keys.')}</p>
</div>
<div class="tokens graph-card"><div class="label">{t('Чат и три агента · токены','Main thread and three agents · tokens')}</div>
<strong>{number(last['total_tokens'])}</strong>
<div class="composition" aria-hidden="true"><i style="width:{fraction:.6f}%"></i><i style="width:{100*unique/last['total_tokens']:.6f}%"></i><i style="flex:1"></i></div>
<dl><div><dt>{t('Кэш','Cached')} · {fmt(fraction,1)}%</dt><dd>{number(last['cached_input_tokens'])}</dd></div>
<div><dt>{t('Новый вход','Fresh input')}</dt><dd>{number(unique)}</dd></div>
<div><dt>{t('Выход','Output')}</dt><dd>{number(last['output_tokens'])}</dd></div></dl>
<p class="micro">{t('Кэш учитывает повторное чтение контекста. Счётчик включает работу над оформлением до среза.','The cache counts reused context. The snapshot includes editing up to the cutoff.')}</p></div></div>
<div class="usage"><h3>{t('Токены с учётом кэша','Tokens including cache')}</h3><p class="micro">GPT-6.3 Astra · Ultra &nbsp; / &nbsp; {t('Срез','Snapshot')} {stamp(time(last['utc']))} UTC</p>{participants}</div>
<details><summary>{t('Время и токены отдельных этапов','Time and tokens by tracked goal')}</summary>
<p>{t('Интервал сессии','Session window')} · {stamp(first)} — {stamp(time(last['utc']))} UTC. {t('В общую сумму входят четыре потока диалога с повторным чтением контекста. Счётчики целей ниже перекрываются с ней. Стоимость неизвестна.','Usage sums four conversation threads with repeated context. Goal counters below overlap these totals. Cost is unknown.')}</p>
<table><thead><tr><th>{t('Версия','Version')}</th><th>{t('Активное время','Active time')}</th><th>{t('Токены','Tokens')}</th></tr></thead><tbody>{rows}</tbody></table>
<p class="micro">{t('0.78 — исследование до первой паузы. 0.79 — проверка доказательств и поиск литературы. 0.80 — разбор возражений. 0.81 — проверка готовности выпуска и плана лабораторного опыта.','0.78 covers research through the first pause, 0.79 proof and literature review, and 0.80 objections. 0.81 covers the release and laboratory readiness review.')}</p>
{links(('data/metrics.json',t('Срезы · JSON','Snapshots · JSON')),('data/session.json',t('Первая пауза','First pause')))}</details>
"""
    main=read('experiment/results/main.json')['runs']
    cross=read('experiment/results/cross.json')['runs'][0]
    verify=read('experiment/referee/reports/run.json')
    with (root/'experiment/referee/reports/blocks.csv').open() as f:
        blocks=list(csv.DictReader(f))
    assert len(blocks)==len(verify['runs'])==9
    assert all(float(row['wall_s'])==run['wall'] and int(row['first'])==run['first'] for row,run in zip(blocks,verify['runs']))
    count=sum(int(b['inputs']) for b in blocks)
    kept=sum(int(b['kept']) for b in blocks)
    stages=[
        (t('Основная серия','Main sweep'),'N = 64, 128, 256',sum(i['seconds'] for i in main),sum(i['cpu_seconds'] for i in main)),
        (t('Те же входные данные','Same inputs'),'N = 512',cross['wall_seconds'],cross['cpu_seconds']),
        (t('Новые данные','New inputs'),t('9 блоков · 4 сетки','9 batches · 4 grids'),verify['solver_seconds'],sum(i['cpu'] for i in verify['runs']))]
    bars=''
    for title,scale,wall,cpu in stages:
        bars+=f'<div class="bench"><div><b>{title}</b><span>{scale}</span></div><div class="track"><i style="width:{100*wall/stages[-1][2]:.4f}%"></i></div><b>{fmt(wall)} {t("с","s")}</b><span>{fmt(cpu)} {t("с","s")}</span></div>'
    return result+f"""
<div id="runtime"><h3>{t('Время расчётов на Mac','Computation time on Mac')}</h3><p class="micro">MacBook Pro · Apple M5 · {t('10 ядер CPU · 16 ГБ памяти','10 CPU cores · 16 GB memory')} · macOS 27.0.1</p><p class="micro">{t('Численный решатель · 10 потоков · без архивации','Numerical solver · 10 threads · excludes compression')}</p>
<div class="bench bench-head"><span>{t('Серия','Run')}</span><span></span><span>{t('Прошло','Elapsed')}</span><span>CPU</span></div>
{bars}</div>
<p id="stress">{t('На четырёх сетках получено','Four grids produced')} {number(count*4)} {t('строк для','rows for')} {number(count)} {t('новых конфигураций. Отбор прошли','new configurations. The filter retained')} {number(kept)}. {t('Время CPU суммируется по потокам.','CPU time sums the work of parallel threads.')}</p>
{links(('experiment/results/main.json',t('Серия · JSON','Main · JSON')),('experiment/results/cross.json','N = 512'),('experiment/referee/reports/blocks.csv',t('Девять блоков · CSV','Nine batches · CSV')),('#critique',t('Возражения','Objections')),('VERIFICATION.md',t('Методика','Methods')),(book,t('112 эссе · PDF','112 essays · PDF')),('materials.zip',t('Материалы · ZIP','Materials · ZIP')))}
</section>"""
