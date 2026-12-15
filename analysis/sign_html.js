// Build a single readable, script-free file from trusted local notes.
// Build dependencies: katex@0.16.22, marked@17.0.5. No runtime dependencies.
const path = require('node:path');
const fs = require('node:fs');
const { pathToFileURL } = require('node:url');
const katex = require(process.env.SIGN_KATEX || 'katex');
const dir = path.resolve(__dirname,'../notes');
const clocks=process.argv.includes('--clocks');
const phase=process.argv.includes('--phase');
const strata=process.argv.includes('--strata');
const rigidity=process.argv.includes('--rigidity');
const memory=process.argv.includes('--phase-memory');
const horizon=process.argv.includes('--horizon-memory');
const silent=process.argv.includes('--silent');
const collapse=process.argv.includes('--collapse');
const cosmic=process.argv.includes('--cosmic');
const interior=process.argv.includes('--interior');
const fixed=process.argv.includes('--fixed-mass');
const boosted=process.argv.includes('--boosted-shell');
const upper=process.argv.includes('--upper');
const threshold=process.argv.includes('--threshold');
const affine=process.argv.includes('--affine');
const neck=process.argv.includes('--neck');
const tension=process.argv.includes('--tension');
const reach=process.argv.includes('--reach');
const visibility=process.argv.includes('--visibility');
const exchange=process.argv.includes('--exchange');
const sensing=process.argv.includes('--sensing');
const scales=process.argv.includes('--scales');
const logarithm=process.argv.includes('--logarithm');
const oscillations=process.argv.includes('--oscillations');
const simultaneous=process.argv.includes('--simultaneous');
const kottler=process.argv.includes('--kottler');
const critical=process.argv.includes('--critical');
const cert=process.argv.includes('--dual-cert'), ext=process.argv.includes('--dual-ext');
const dual=cert||ext||process.argv.includes('--dual'), dualKey=cert?'dual-cert':ext?'dual-ext':'dual';
const saturation=process.argv.includes('--saturation');
const coefficient=process.argv.includes('--coefficient');
const unique=process.argv.includes('--unique');
const bending=process.argv.includes('--bending');
const envelope=process.argv.includes('--finite-bound');
const finite=process.argv.includes('--finite');
const nariai=process.argv.includes('--nariai');
const origin=process.argv.includes('--origin');
const radar=process.argv.includes('--radar');
const parts=threshold?[["mass","Порог массы"],["mass-check","Проверки"],["density-bound","Плотность"],["dust-bound","Два потока"]]:affine?[["affine","Точная верхняя грань"],["affine-flux","Концентрация"],["affine-check","Проверки"]]:neck?[["neck","Конструкция"],["crossing","Запрет"],["focusing","Фокусировка"],["neck-vacuum","Второе решение"],["neck-literature","Литература"]]:tension?[["pretrap","Ранний запуск"],["narrow","Устойчивость знака"],["pressure-path","Геометрия"],["potential-bound","Потенциал"],["matter-end","Запрет"],["tension","Граница"],["tension-mass","Масса"]]:reach?[['reach','Сравнение'],['collection','Сбор сигналов'],['second-end','Регулярные концы'],['null-dichotomy','Негладкая граница']]:visibility?[['visibility','Световой контакт'],['two-poles','Жёсткость'],['vacuum-anchor','Внешний сигнал'],['closed-record','Передача при отскоке']]:exchange?[['exchange','Запись в поле'],['return-cost','Цена записи'],['cosmic-record','Космологический след'],['equal-tail','Случай равенства']]:sensing?[['sensing','Чтение знака'],['observer-time','Собственное время'],['signed-tail','Контрпример']]:scales?[['scales','Площадь и поле'],['scale-stability','Оценка устойчивости']]:logarithm?[['logarithm','Необходимая потеря'],['log-profile','Достижимость']]:oscillations?[['oscillations','Связи на срезе'],['edge-upper','Точный перенос'],['edge-lower','Конструкция'],['edge-cost','Ограничение на производную радиуса']]:simultaneous?[['simultaneous','Сферический коллапс']]:kottler?[['kottler','Сферический коллапс']]:critical?[['critical','Сферический коллапс']]:dual?[[dualKey,cert?'Контрольный случай':ext?'Глубокое падение':'Сферический коллапс']]:upper?[['upper','Произвольная геометрия среза']]:saturation?[['saturation','Условия равенства']]:coefficient?[['coefficient','Вариация поля']]:unique?[['unique','Оптимизация']]:bending?[['bending','Коллапс и внешняя кривизна']]:envelope?[['envelope','Приливы и энергия']]:finite?[['finite','Сферический коллапс']]:fixed?[['fixed','Условие насыщения']]:boosted?[['boosted','Рост поля на наклонном срезе']]:nariai?[['nariai','Энергия начальных данных']]:origin?[['origin','Коллапс из регулярных данных']]:radar?[['radar','Радарная ширина']]:interior?[['interior','Поле в захваченной области']]:cosmic?[['cosmic','Коллапс и расширение']]:collapse?[['collapse','Скалярный коллапс']]:silent?[['silent','Исходящая волна']]:horizon?[['horizon','Внешний горизонт']]:memory?[['memory','Память поздних измерений']]:rigidity?[['rigidity','Осцилляции конформной метрики']]:strata?[['strata','Самогравитирующее поле']]:phase?[['trace','Исключительные множества']]:clocks?[
  ['split','Бит и общий сигнал'],
  ['shadow','Порог видимости'],
  ['threshold','Единственность порога'],
  ['limit','Закон ослабления'],
  ['orbits','Свободные траектории'],
  ['map','Измерение по часам'],
  ['volterra','Метод Вольтерры'],
  ['sampling','Конечные отсчёты'],
  ['run','112 расчётов'],
  ['literature','Проверка и источники']
]:[
  ['map','Теорема и доказательство'],
  ['data','Начальный срез'],
  ['flow','Эволюция и связи'],
  ['linear','Линейная оценка'],
  ['read','Два приёмника'],
  ['barrier','Барьер захвата'],
  ['run','Численный расчёт'],
  ['literature','Предшественники']
];
const source=id=>threshold||affine||neck||tension||reach||visibility||exchange||sensing||scales||logarithm||oscillations?id+'.md':simultaneous?'simultaneous.md':kottler?'kottler.md':critical?'critical.md':dual?dualKey+'.md':upper?'upper.md':saturation?'saturation.md':coefficient?'coefficient.md':unique?'unique.md':bending?'curvature-budget.md':envelope?'finite-bound.md':finite?'finite-energy.md':fixed?'fixed-mass-draft.md':boosted?'boosted-shell-draft.md':nariai?'nariai-energy.md':origin?'origin-bound.md':radar?'radar-limit.md':interior?'interior-bound.md':cosmic?'cosmic-edge.md':collapse?'regular-collapse.md':silent?'silent-exterior.md':horizon?'horizon-memory.md':memory?'phase-memory.md':rigidity?'phase-rigidity.md':strata?'phase-strata.md':phase?'phase-trace.md':clocks?'clock-'+id+'.md':id==='linear'?'horizon-record.md':'sign-'+id+'.md';
const intro=`
<!doctype html>
<html lang="ru"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Восстановление скалярного импульса · Ветвь τ</title>
<style>
:root{color-scheme:dark;--bg:#0b0b0d;--ink:#e8e8ed;--soft:#aaaab6;--rule:#343439;--accent:#9ee2c2}
*{box-sizing:border-box}
body{background:var(--bg);color:var(--ink);margin:0;font:18px/1.6 Georgia,"Times New Roman",serif}
main,header{width:min(1180px,92%);margin:auto}
header{border-bottom:1px solid var(--rule);padding:22px 0;display:flex;align-items:center;justify-content:space-between;gap:14px}
a{color:inherit;text-underline-offset:4px;text-decoration-color:#73737e}
a:hover,a:focus{color:var(--accent)}
header,a.source,aside,.meta,h1,h2,h3,h4,summary,.top{font-family:system-ui,sans-serif}
header,.source,aside,.meta,.top{font-size:14px;line-height:1.55}
header b{font-size:18px}
main{display:grid;grid-template-columns:minmax(200px,242px) minmax(0,840px);gap:clamp(25px,6vw,87px);padding:42px 0 90px}
aside{align-self:start;position:sticky;top:24px}
nav a{display:block;padding:10px 0;text-decoration:none;border-bottom:1px solid var(--rule)}
nav a span{font:12px monospace;color:var(--soft);margin-right:11px}
article{min-width:0}
h1,h2,h3,h4{line-height:1.15;letter-spacing:-.035em;text-wrap:balance}
h1{font-size:clamp(31px,4.1vw,53px);margin:19px 0 25px}
h2{font-size:clamp(25px,3vw,33px);margin:14px 0 21px}
h3{font-size:clamp(21px,2.4vw,25px);margin:1.55em 0 .6em}
h4{font-size:19px;margin:1.4em 0 .55em}
p,li{overflow-wrap:anywhere} p{margin:1em 0}
li{margin:.65em 0}
.meta{color:var(--soft)}
em,strong,b,h1,h2,h3,h4{color:white}
.source{color:var(--soft)}
.eyebrow{font:12px ui-monospace,monospace;text-transform:uppercase;letter-spacing:.1em;color:var(--accent)}
section{border-top:1px solid var(--rule);margin-top:38px;padding-top:24px;scroll-margin-top:10px}
.bar{display:flex;justify-content:space-between;align-items:center;gap:10px}
.formula,.table,pre{max-width:100%;overflow-x:auto;padding:14px 10px;margin:14px 0;background:#121216;border-left:2px solid #42424c}
.formula math{width:max-content;min-width:100%;margin:0 auto}
.formula math+math{margin-top:10px}
math{font-family:"STIX Two Math","Cambria Math","Latin Modern Math",math;font-size:1.07em}
p math,li math{font-size:1.02em}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}
td,th{padding:8px 12px;border-bottom:1px solid var(--rule);text-align:left;white-space:nowrap}
code{font-size:.86em}
.notice{border-left:2px solid var(--accent);padding-left:16px}
.top{color:var(--soft);display:inline-block;margin-top:16px}
@media(max-width:850px){
  main{display:block;padding-top:22px}
  aside{position:static;margin-bottom:32px}
  nav{display:grid;grid-template-columns:1fr 1fr;column-gap:18px}
  nav a{padding:7px 0}
  body{font-size:17px}
  p math,li math{max-width:100%;overflow:auto}
}
@media(max-width:520px){
  .table{font-size:15px}td,th{padding:6px 7px}
  #map table,#map tbody,#map tr,#map td{display:block;width:100%}
  #map thead{display:none}
  #map td:not(:first-child){display:flex;align-items:center;justify-content:space-between;gap:4px}
  #map td:first-child{font-weight:bold;color:var(--accent)}
  #map td:nth-child(2)::before{content:"Старт"}
  #map td:nth-child(3)::before{content:"Сечение"}
  #map td:last-child::before{content:"G"}
  #map tr+tr{margin-top:8px}
  aside{font-size:12px}nav a span{display:none}nav{column-gap:11px}
  header{font-size:12px}
  .formula{font-size:16px}
  .inline{display:inline-block;vertical-align:middle;max-width:100%;overflow-x:auto;overflow-y:hidden}
  .inline math{display:block;width:max-content;max-width:none;padding:2px 0}
}
</style></head>
<body id="top"><header><b>Ветвь τ</b><a href="../signs.ru.html">← Интерактивная модель</a><span>0.49 · RU</span></header>
<main><aside><div class="eyebrow">Содержание</div><nav>`;
async function build(){
  const {marked}=await import(pathToFileURL(require.resolve(process.env.SIGN_MARKED || 'marked')).href);
  let output=intro+parts.map(([id,title],i)=>'<a href="#'+id+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+title+'</a>').join('\n')+
  `</nav></aside>
  <article>
    <div class="eyebrow">Математическая физика · Обратная задача</div>
    <h1>Восстановление скалярного импульса в пространстве с чёрной дырой</h1>
    <p>Две записи с одинаковой начальной плотностью энергии можно различить в захваченной области, даже если первая половина внешнего профиля у них совпадает. На полном интервале меток восстановление однозначно для указанного ниже класса малых данных.</p>
    <p class="meta notice">Рабочее доказательство. Проведены внутренняя проверка с участием ИИ и независимые вычисления линейного предела. Внешней рецензии нет. Приоритет не установлен. Приём записи после отскока в этой постановке не доказан.</p>
    <p class="meta"><a href="#map-6">Точная степень 2/3</a> · <a href="#map-7">Совпадение на половине интервала</a> · <a href="#literature-2">Контрпример</a> · <a href="#run">384 расчёта</a></p>`;
  if(phase){
    const nav=['Условия и теорема','Переход между фазами','Единственность следа','Оценка отклонения','Мера исключений','Каноническое поле','Локальный пример','Резкость оценки','Сопоставление'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Исключения на конформной границе</title>')
      .replace('../signs.ru.html','../clocks.ru.html#theorem50').replace('0.49 ·','03 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#trace-'+(i+1)+'"><span>0'+(i+1)+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая космология · Дополнение 03</div>
       <h1>Исключительные множества на конформной границе</h1>
       <p class="meta"><a href="phase-trace.md">Исходный текст</a> · <a href="../tests/check_phase_trace.py">Символьная проверка</a> · <a href="#trace-8">Обратная конструкция</a></p>`;
  }
  if(fixed||boosted){
    const nav=fixed?['Условие насыщения','Входящий луч','Перенос','Лучи из центра','Длина среза','Оценка','Достаточность']:['Условия','Начальные данные','Поле и метрика','Продолжение','Оценки','Измерение','Заданная скорость'];
    const title=fixed?'Цена достижения предельного коэффициента':'Входящая волна при растущей массе';
    const key=parts[0][0];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../nariai.ru.html#mass59').replace('0.49 ·','12 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#'+key+'-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Черновик для проверки · Дополнение 12</div>
       <h1>${title}</h1>
       <p class="meta"><a href="${source(key)}">Markdown</a> · <a href="origin-bound.ru.html">Предыдущая теорема</a> · <a href="../tests/check_collapse_cost.py">Проверки</a> · <a href="nariai-energy.ru.html">Положительная Λ</a></p>`;
  }
  if(threshold){
    const title='Порог массы и цена приближения к грани';
    const nav=[["mass","Теорема о массе"],["mass-1","Необходимость"],["mass-2","Построение"],["mass-5","Будущая граница"],["mass-check","Контроль"],["mass-check-3","Запрет выхода"],["density-bound","Плотность · проект"],["density-bound-4","Предел"],["density-bound-5","Семейство"],["dust-bound","Два потока · проект"],["dust-bound-6","Литература"]];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../threshold.ru.html').replace('0.49 ·','31 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 31</div>
       <h1>${title}</h1>
       <p class="meta">Рабочие доказательства GPT-6.3 Astra. Независимой рецензии нет. Оценки плотности и их достижимость оставлены для отдельной проверки. <a href="affine.ru.html">Аффинная грань</a> · <a href="../tests/check_mass_threshold.py">Проверки</a> · <a href="../index.ru.html">Эксперимент</a></p>`;
  }
  if(affine){
    const title='Граница радиуса и концентрация энергии';
    const nav=[["affine","Теорема о радиусе"],["affine-2","Строгая оценка"],["affine-3","Система уравнений"],["affine-4","Предыстория"],["affine-5","Два пакета"],["affine-6","Срез Коши"],["affine-7","Будущая граница"],["affine-flux","Предельный поток"],["affine-flux-2","Нижняя оценка"],["affine-flux-3","Достижимость"],["affine-check","Вычисления"],["affine-check-2","Пик потока"],["affine-check-3","Литература"]];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../affine.ru.html').replace('0.49 ·','30 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 30</div>
       <h1>${title}</h1>
       <p class="meta"><a href="affine.md">Markdown</a> · <a href="#affine-eq-A3">Геометрия</a> · <a href="#affine-eq-A19">Будущий край</a> · <a href="neck.ru.html">Предыдущий результат</a> · <a href="../tests/check_affine.py">Проверки</a></p>`;
  }
  if(neck){
    const title='Как возникает горловина';
    const nav=[["neck","Результат"],["neck-1","Фон и поля"],["neck-2","Начальный срез"],["neck-3","Сшивка"],["neck-4","Два знака"],["neck-5","Горловина"],["neck-6","Приём"],["neck-7","Численные данные"],["neck-8","Плоский конец"],["crossing","Необходимые условия"],["crossing-2","Пересечение лучей"],["crossing-3","Форма ловушки"],["crossing-5","Прошлая неполнота"],["crossing-6","Радиус и длина луча"],["focusing","Без симметрии"],["focusing-3","Интеграл Риччи"],["focusing-5","Контрпроверки"],["neck-vacuum","Вакуумная внешность"],["neck-literature","Литература"],["neck-literature-3","Контрпример"]];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../neck.ru.html').replace('0.49 ·','29 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 29</div>
       <h1>${title}</h1>
       <p class="meta"><a href="neck.md">Markdown</a> · <a href="#neck-eq-G8">Геометрия</a> · <a href="#neck-eq-G19">Расчёт</a> · <a href="tension.ru.html">Предыдущий результат</a> · <a href="../tests/check_neck.py">Проверки</a></p>`;
  }
  if(tension){
    const title='Сигнал после отскока';
    const nav=[["pretrap","Запись до захвата"],["pretrap-2","Часы и точность"],["pretrap-3","Численный контроль"],["pretrap-4","Литература"],["narrow","Узкая запись"],["narrow-3","Изменение массы поля"],["pressure-path","Закон давления"],["pressure-path-2","Геометрия"],["pressure-path-3","Два поля"],["pressure-path-4","Внешний конец"],["pressure-path-5","Конформная система"],["pressure-path-6","Причинность"],["pressure-path-7","Запись в захвате"],["potential-bound","Скалярный потенциал"],["potential-bound-5","Класс роста"],["potential-bound-7","Предел высоты"],["matter-end","Условия запрета"],["matter-end-2","Доказательство"],["tension","Локальная граница"],["tension-3","Время и угол"],["tension-mass","Внешняя масса"],["tension-mass-4","Достижимость"]];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../tension.ru.html').replace('0.49 ·','28 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 28</div>
       <h1>${title}</h1>
       <p class="meta"><a href="pretrap.md">Markdown</a> · <a href="#pressure-path-eq-10">Геометрия</a> · <a href="#pretrap-eq-E5">Расчёт</a> · <a href="reach.ru.html">Предыдущий результат</a> · <a href="../tests/check_tension.py">Проверки</a></p>`;
  }
  if(reach){
    const title='Предел связи при коллапсе';
    const nav=[['reach','Сфера и вещество'],['reach-2','Сравнение'],['reach-3','Угол и часы'],['reach-4','Цена изменения поля'],['reach-5','Будущая граница'],['collection','Общий приём'],['collection-2','Порог'],['collection-3','Время и кривизна'],['collection-4','Короткий импульс'],['second-end','Все компоненты'],['second-end-4','Оптический минимум'],['second-end-5','Ограниченный радиус'],['null-dichotomy','Негладкий край'],['null-dichotomy-3','Площадь'],['null-dichotomy-5','Критерий'],['null-dichotomy-7','Контрпример']];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../reach.ru.html').replace('0.49 ·','27 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 27</div>
       <h1>${title}</h1>
       <p class="meta"><a href="reach.md">Markdown</a> · <a href="#reach-eq-D7">Геометрия</a> · <a href="#collection-eq-C11">Расчёт</a> · <a href="visibility.ru.html">Предыдущий результат</a> · <a href="../tests/check_reach.py">Проверки</a></p>`;
  }
  if(visibility){
    const title='Видимость сигнала';
    const nav=[['visibility','Световой контакт'],['visibility-2','Направления'],['visibility-4','Поля'],['two-poles','Две точки'],['two-poles-3','Кривизна'],['vacuum-anchor','Чёрная дыра'],['vacuum-anchor-3','Временная функция'],['closed-record','Замкнутый отскок'],['closed-record-2','Связи'],['closed-record-3','Полнота'],['closed-record-4','Отклик'],['closed-record-6','Нулевое поле'],['closed-record-7','Метод расчёта']];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../visibility.ru.html').replace('0.49 ·','26 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 26</div>
       <h1>${title}</h1>
       <p class="meta"><a href="visibility.md">Markdown</a> · <a href="#visibility-eq-V4">Геометрия</a> · <a href="#closed-record-eq-L12">Запись</a> · <a href="exchange.ru.html">Предыдущий результат</a> · <a href="../tests/check_visibility.py">Проверки</a></p>`;
  }
  if(exchange){
    const title='Запись в поле';
    const nav=[['exchange','Поле и геометрия'],['exchange-2','Запись'],['exchange-3','Граница связи'],['exchange-4','Возврат'],['return-cost','Цена отклонения'],['return-cost-2','Тензор Риччи'],['return-cost-3','Поворот потока'],['cosmic-record','Будущая граница'],['cosmic-record-2','Величина записи'],['cosmic-record-3','Связность пределов'],['equal-tail','Равные времена'],['equal-tail-2','Сохранение знака'],['equal-tail-3','Сдвиг баланса'],['equal-tail-5','Два нуля']];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../exchange.ru.html').replace('0.49 ·','25 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 25</div>
       <h1>${title}</h1>
       <p class="meta"><a href="exchange.md">Markdown</a> · <a href="#exchange-eq-C6">Запись</a> · <a href="#return-cost-eq-J7">Цена</a> · <a href="sensing.ru.html">Предыдущий результат</a> · <a href="../tests/check_exchange.py">Проверки</a></p>`;
  }
  if(sensing){
    const title='Чтение знака';
    const nav=[['sensing','Знак поля'],['sensing-3','Общая ориентация'],['sensing-4','Точная цена чтения'],['sensing-5','Бюджет ошибки'],['sensing-6','Собственные часы'],['sensing-7','Критическая скорость'],['sensing-8','Проверки'],['observer-time','Длительность'],['signed-tail','Контрпример'],['signed-tail-4','Два нуля'],['signed-tail-5','Полная вариация']];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../sensing.ru.html').replace('0.49 ·','24 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 24</div>
       <h1>${title}</h1>
       <p class="meta"><a href="sensing.md">Markdown</a> · <a href="#sensing-eq-16">Кубит</a> · <a href="#sensing-eq-28">Скорость</a> · <a href="scales.ru.html">Предыдущий результат</a> · <a href="../tests/check_sensing.py">Проверки</a></p>`;
  }
  if(scales){
    const title='Площадь и поле';
    const nav=[['scales','Распределение площади'],['scales-2','Оценка дефицита'],['scales-3','Остаток'],['scales-4','Логарифмическая шкала'],['scales-5','Два измерения'],['scales-6','Порог прибора'],['scale-stability','Оценка устойчивости'],['scale-stability-4','Ошибки переноса'],['scales-7','Проверки']];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../scales.ru.html').replace('0.49 ·','23 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 23</div>
       <h1>${title}</h1>
       <p class="meta"><a href="scales.md">Markdown</a> · <a href="#scales-eq-20">Показания</a> · <a href="#scales-eq-28">Насыщение</a> · <a href="logarithm.ru.html">Предыдущий результат</a> · <a href="../tests/check_scales.py">Проверки</a></p>`;
  }
  if(logarithm){
    const title='Логарифмическая поправка';
    const nav=[['logarithm','Теорема'],['logarithm-2','Почти максимальный отклик'],['logarithm-3','Ширина потока'],['logarithm-4','Два световых направления'],['logarithm-5','Коэффициент потери'],['log-profile','Достижимость'],['log-profile-2','Вариация при фиксированном радиусе'],['log-profile-3','Точные связи'],['log-profile-4','Ограничение приливов'],['log-profile-5','Полная вариация'],['logarithm-6','Границы и проверка']];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../logarithm.ru.html').replace('0.49 ·','22 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 22</div>
       <h1>${title}</h1>
       <p class="meta"><a href="logarithm.md">Markdown</a> · <a href="#logarithm-eq-4">Критический режим</a> · <a href="#log-profile-eq-P1">Достижимость</a> · <a href="oscillations.ru.html">Предыдущий результат</a> · <a href="../tests/check_logarithm.py">Проверки</a></p>`;
  }
  if(oscillations){
    const title='Геометрия на пределе';
    const nav=[['oscillations','Данные на кольце'],['oscillations-2','Число осцилляций'],['oscillations-3','Оба знака кривизны'],['oscillations-4','Резкость оценок'],['oscillations-5','Связь с измерением'],['oscillations-6','Два горизонта'],['edge-upper','Верхняя граница'],['edge-lower','Нижняя граница'],['edge-cost','Ограничение радиуса'],['edge-cost-6','Профиль массы'],['oscillations-7','Источники и проверка']];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../oscillations.ru.html').replace('0.49 ·','21 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map(([key,label],i)=>'<a href="#'+key+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 21</div>
       <h1>${title}</h1>
       <p class="meta"><a href="oscillations.md">Markdown</a> · <a href="#oscillations-eq-5">Кривизна</a> · <a href="#edge-cost-eq-1">Ограничение G</a> · <a href="simultaneous.ru.html">Два предела</a> · <a href="../tests/check_oscillations.py">Проверки</a></p>`;
  }
  if(simultaneous){
    const key=parts[0][0];
    const title='Совместный предел при коллапсе';
    const nav=['Результат','Критерий края','Сшивка','Внешний поток','Исключение меток','Верхняя оценка','Без приливного предела','Сглаживание','Достижимость','Режим плато','Следствия','Проверки'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../simultaneous.ru.html').replace('0.49 ·','20 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map((label,i)=>'<a href="#'+key+'-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 20</div>
       <h1>${title}</h1>
       <p class="meta"><a href="${key}.md">Markdown</a> · <a href="#simultaneous-eq-4">Предел</a> · <a href="#simultaneous-eq-44">Радиусы</a> · <a href="kottler.ru.html">Положительная Λ</a> · <a href="../tests/check_simultaneous.py">Проверки</a></p>`;
  }

  if(kottler){
    const key=parts[0][0];
    const title='Коллапс при положительной Λ';
    const nav=['Результат','Профили','Внешний барьер','Перенос','Локальная оценка','Срез Коши','Эволюция','Траектория','Достижимость','Порог','Поправка','Строгий рост','Предел Нариаи','Проверка'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../kottler.ru.html').replace('0.49 ·','19 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map((label,i)=>'<a href="#'+key+'-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 19</div>
       <h1>${title}</h1>
       <p class="meta"><a href="${key}.md">Markdown</a> · <a href="#kottler-eq-4">Предел</a> · <a href="#kottler-eq-38">Энергия</a> · <a href="critical.ru.html">Λ = 0</a> · <a href="../tests/check_kottler.py">Проверки</a></p>`;
  }

  if(critical){
    const key=parts[0][0];
    const title='Два ограничения на изменение поля';
    const nav=['Теоремы','Профили','Радиус','Длина','Цена длины','Начальные данные','Эволюция','Геодезическая','Сглаживание','Малый зазор','Первая поправка','Точный порог','Без предела приливов','Ниже порога','Ширина полосы','Геометрия кольца','Вычисления','Литература'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../critical.ru.html').replace('0.49 ·','18 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map((label,i)=>'<a href="#'+key+'-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 18</div>
       <h1>${title}</h1>
       <p class="meta"><a href="${key}.md">Markdown</a> · <a href="#critical-eq-4">Предел</a> · <a href="#critical-eq-39">Энергия</a> · <a href="dual.ru.html">Два потока</a> · <a href="../tests/check_critical.py">Проверки</a></p>`;
  }
  if(dual){
    const key=parts[0][0];
    const title=cert?'Сертификат при M = 1 и ρ = ½':ext?'Единственность универсальной поправки':'Вариация скалярного поля при двух начальных потоках';
    const nav=cert?['Средняя часть','Боковые части','Единственность','Ограждения','Масса оболочки','Поток']:ext?['Производная','Конечный отрезок','Бесконечный хвост','Единственность']:['Теорема','Два отклика','Две меры','Геометрия','Верхняя оценка','Начальные данные','Эволюция','Нижняя оценка','Знак производной','Три параметра','Выигрыш','Концентрация','Критерий','Потеря','Радиус оболочки','Проверка'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../dual.ru.html').replace('0.49 ·','17 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map((label,i)=>'<a href="#'+key+'-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 17</div>
       <h1>${title}</h1>
       <p class="meta"><a href="${key}.md">Markdown</a> · <a href="dual.ru.html#dual-eq-1">Теорема</a> · <a href="dual-cert.ru.html">Сертификат</a> · <a href="dual-ext.ru.html">Универсальная поправка</a> · <a href="../dual.ru.html">Модель</a></p>`;
  }
  if(upper||saturation){
    const key=parts[0][0];
    const title=upper?'Верхняя оценка для произвольного среза':'Что требуется для предельного роста поля?';
    const nav=upper?['Утверждение','Область и следы','Оценка длины','Геометрия','Геодезическая','Парный импульс','Два параметра','Сопоставление','Область проверки']:['Точный предел','Время и масса','Доли энергии','Радиусы','Поток на срезе','Проверка'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../sharp.ru.html').replace('0.49 ·','16 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map((label,i)=>'<a href="#'+key+'-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 16</div>
       <h1>${title}</h1>
       <p class="meta"><a href="${key}.md">Markdown</a> · <a href="coefficient.ru.html#coefficient-eq-28">Снизу</a> · <a href="upper.ru.html#upper-eq-2">Сверху</a> · <a href="saturation.ru.html#saturation-eq-1">Равенство</a> · <a href="../tests/check_sharp.py">Проверка</a></p>`;
  }
  if(coefficient||unique){
    const key=parts[0][0];
    const title=unique?'Где максимум коэффициента?':'Изменение поля при падении';
    const nav=unique?['Критерий','Свойства ядра','Производная','Большой аргумент','Малый аргумент','Единственность','Сертификат']:['Нижняя граница','Профили','Начальные связи','Стыки и масса','Эволюция','Ядро','Геодезическая','Вариация','Два профиля','Расширения','Максимум','Быстрота','Плато','Смена знака','Достижимость','Проверка','Литература'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>'+title+'</title>')
      .replace('../signs.ru.html','../coefficient.ru.html').replace('0.49 ·','15 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      .replace('</style>', 'aside{max-height:calc(100vh - 45px);overflow:auto} nav a{padding:6px 0} @media(max-width:860px){aside{max-height:none}}</style>')
      +nav.map((label,i)=>'<a href="#'+key+'-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 15</div>
       <h1>${title}</h1>
       <p class="meta"><a href="${key}.md">Markdown</a> · <a href="coefficient.ru.html#coefficient-eq-28">Коэффициент</a> · <a href="coefficient.ru.html#coefficient-eq-32">Смена знака</a> · <a href="unique.ru.html">Единственность</a></p>`;
  }
  if(bending){
    const nav=['Три ограничения','Перенос','Один знак','Граница без энергии','Семейство данных','Условия возврата','Масса и энергия','Эволюция','Приливы и масштабы','Проверки и источники'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Кривизна среза и предел роста поля</title>')
      .replace('../signs.ru.html','../bending.ru.html').replace('0.49 ·','14 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#bending-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 14</div>
       <h1>Что меняет начальная геометрия?</h1>
       <p class="meta"><a href="curvature-budget.md">Markdown</a> · <a href="#bending-eq-5">Границы</a> · <a href="#bending-eq-28">Порог</a> · <a href="#bending-10">Проверки</a></p>`;
  }
  if(envelope){
    const nav=['Область прошлого','Световые оценки','Длина на срезе','Дальний поток','Ранний поток','Второе направление','Перенос','Точный порядок'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Верхняя оценка и точный порядок роста поля</title>')
      .replace('../signs.ru.html','../finite.ru.html#mass60').replace('0.49 ·','13 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#envelope-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 13 · Часть II</div>
       <h1>Как быстро может расти поле?</h1>
       <p class="meta"><a href="finite-bound.md">Markdown</a> · <a href="finite-energy.ru.html">Часть I</a> · <a href="#envelope-eq-22">Две границы</a> · <a href="#envelope-eq-23">Порог</a></p>`;
  }
  if(finite){
    const nav=['Теорема','Уравнения','Начальные данные','Центр и масса','Эволюция','Перенос среднего','Свободное падение','Цена конструкции','Вычисления','Сопоставление'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Скалярный коллапс при фиксированной массе и энергии</title>')
      .replace('../signs.ru.html','../finite.ru.html').replace('0.49 ·','13 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#finite-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 13 · Часть I</div>
       <h1>Достаточно ли ограничить начальную энергию?</h1>
       <p class="meta"><a href="finite-energy.md">Markdown</a> · <a href="#finite-eq-3">Оценка</a> · <a href="#finite-eq-4">Асимптотика</a> · <a href="#finite-9">Проверка</a> · <a href="finite-bound.ru.html">Часть II</a></p>`;
  }
  if(nariai){
    const nav=['Две теоремы','Нижняя грань','Однородное сжатие','Смена режима','Конечная поправка','Полный срез','Достижимость','Вычисления','Сопоставление'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Начальная энергия и сжатие вблизи решения Нариаи</title>')
      .replace('../signs.ru.html','../nariai.ru.html').replace('0.49 ·','12 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#nariai-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 12</div>
       <h1>Как сильно может измениться поле при конечной начальной энергии</h1>
       <p class="meta"><a href="nariai-energy.md">Markdown</a> · <a href="#nariai-eq-3">Инфимум</a> · <a href="#nariai-eq-6">Поправка</a> · <a href="#nariai-8">Проверка</a></p>`;
  }
  if(origin){
    const nav=['Две теоремы','Световые лучи','Уравнения','Время прохождения','Малые скорости','Верхняя оценка','Точные решения','Начальные данные','Чёрная дыра','Расчёты и источники'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Вариация поля при коллапсе</title>')
      .replace('../signs.ru.html','../origin.ru.html').replace('0.49 ·','11 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#origin-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 11</div>
       <h1>Как приливы ограничивают изменение поля при коллапсе</h1>
       <p class="meta"><a href="origin-bound.md">Markdown</a> · <a href="#origin-eq-4">Асимптотика</a> · <a href="#origin-8">Достижимость</a> · <a href="#origin-9">Следствия</a> · <a href="#origin-10">Проверка</a></p>`;
  }
  if(radar){
    const nav=['Два предела','Приливы и часы','Боковая задача','Оптимальный выбор','Световые ромбы','Достижимость','Критический заряд','Космология','Проверка','Предшественники'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Изменение поля на полосе конечной ширины</title>')
      .replace('../signs.ru.html','../radar.ru.html').replace('0.49 ·','10 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#radar-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 10</div>
       <h1>Как размер области измерения ограничивает сигнал</h1>
       <p class="meta"><a href="radar-limit.md">Markdown</a> · <a href="#radar-eq-4">Точная граница</a> · <a href="#radar-7">Исключение</a> · <a href="#radar-9">Расчёты</a> · <a href="#radar-10">Источники</a></p>`;
  }
  if(interior){
    const nav=['Три результата','Точный максимум','Строгий интервал','Конечность и заряд','Нулевой радиус','Данные коллапса','Два наблюдателя','Отношение площадей','Проверка и источники'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Поле внутри захваченной сферы</title>')
      .replace('../signs.ru.html','../interior.ru.html').replace('0.49 ·','09 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#interior-'+(i+1)+'"><span>0'+(i+1)+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 09</div>
       <h1>Где сохраняется запись при коллапсе</h1>
       <p class="meta"><a href="interior-bound.md">Markdown</a> · <a href="#interior-eq-8">Сертификат</a> · <a href="#interior-4">Критерий</a> · <a href="#interior-7">Ранняя утечка</a> · <a href="#interior-9">Источники</a></p>`;
  }
  if(cosmic){
    const nav=['Две теоремы','Начальный срез','Регулярность края','Перенос волны','Предельное поле','Два прибора','Образование ловушки','Три части волны','Критерий для фаз','Расчёты и источники'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Первый след коллапса на будущей границе</title>')
      .replace('../signs.ru.html','../cosmic.ru.html').replace('0.49 ·','08 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#cosmic-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая космология · Дополнение 08</div>
       <h1>Где остаётся след коллапса</h1>
       <p class="meta"><a href="cosmic-edge.md">Markdown</a> · <a href="#cosmic-eq-3">Статический радиус</a> · <a href="#cosmic-6">Приёмник</a> · <a href="#cosmic-9">Условие на потенциал</a> · <a href="#cosmic-10">Проверка</a></p>`;
  }
  if(collapse){
    const nav=['Результаты','Данные Коши','Рождение горизонта','Рассеянная волна','Один приёмник','Потеря энергии','Первое излучение','Точность настройки','Расчёты','Сопоставление'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Обратное рассеяние при коллапсе</title>')
      .replace('../signs.ru.html','../formation.ru.html').replace('0.49 ·','07 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#collapse-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 07</div>
       <h1>Как форма волны меняет излучение при коллапсе</h1>
       <p class="meta"><a href="regular-collapse.md">Исходный текст</a> · <a href="#collapse-eq-3">Законы масштаба</a> · <a href="#collapse-eq-18">Первое излучение</a> · <a href="#collapse-8">Компенсация</a> · <a href="#collapse-9">Проверка</a></p>`;
  }
  if(silent){
    const nav=['Постановка','Внешнее решение','Поле излучения','Позднее чтение','Скорость прибора','После прохода','Обратный поток','Прямой импульс','Границы оптимума','Расчёт и источники'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Сигнал после прекращения притока</title>')
      .replace('../signs.ru.html','../silent.ru.html').replace('0.49 ·','06 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#silent-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 06</div>
       <h1>Что можно прочитать после выключения источника</h1>
       <p class="meta"><a href="silent-exterior.md">Исходный текст</a> · <a href="#silent-eq-3">Закон затухания</a> · <a href="#silent-eq-20">Рассеяние</a> · <a href="#silent-9">Оптимум</a> · <a href="#silent-10">Числа</a></p>`;
  }
  if(horizon){
    const nav=['Три утверждения','Уравнения','Конечная полоса','След на горизонте','Обратная задача','Движение прибора','Точность чтения','Два профиля','Оптимальное движение','Расчёт и работы'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Скалярное поле у внешнего горизонта</title>')
      .replace('../signs.ru.html','../readout.ru.html').replace('0.49 ·','05 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#horizon-'+(i+1)+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая физика · Дополнение 05</div>
       <h1>Что можно узнать по потоку через горизонт</h1>
       <p class="meta"><a href="horizon-memory.md">Исходный текст</a> · <a href="#horizon-8">Два профиля</a> · <a href="phase-memory.ru.html">Космология</a> · <a href="#horizon-eq-40">Предел точности</a> · <a href="#horizon-9">Оптимум</a> · <a href="#horizon-10">Числа</a></p>`;
  }
  if(memory){
    const nav=['Постановка','Точный критерий','Два режима','Быстрая ветвь','Геометрия','Срок наблюдения','Пределы вывода'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Что можно прочесть после затухания поля</title>')
      .replace('../signs.ru.html','../strata.ru.html#memory51').replace('0.49 ·','04 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#memory-'+(i+1)+'"><span>0'+(i+1)+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая космология · Дополнение 04</div>
       <h1>Что можно прочесть после затухания поля</h1>
       <p class="meta"><a href="phase-memory.md">Исходный текст</a> · <a href="phase-rigidity.ru.html#rigidity-8">Один отсчёт</a> · <a href="#memory-6">Числа</a></p>`;
  }
  if(rigidity){
    const nav=['Теорема','Растяжение','Символ Риччи','Оценка остатка','Единственность','Точные решения','Размер прибора','Один бит','Предшественники'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Единый предел поля при осцилляциях метрики</title>')
      .replace('../signs.ru.html','../strata.ru.html#rigidity51').replace('0.49 ·','04 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#rigidity-'+(i+1)+'"><span>0'+(i+1)+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая космология · Дополнение 04</div>
       <h1>Когда исчезают все исключения</h1>
       <p class="meta"><a href="phase-rigidity.md">Исходный текст</a> · <a href="phase-strata.ru.html">Три порога</a> · <a href="#rigidity-6">Чёрная дыра и расширение</a></p>`;
  }
  if(strata){
    const nav=['Теорема','Общий критерий','Радиальные уравнения','Точка · горизонт','Прямая · продолжение','Плоскость','Логарифмический вес','Часы наблюдателя','Вычисления и работы'];
    output=intro.replace(/<title>.*?<\/title>/,'<title>Три порога для скалярного поля</title>')
      .replace('../signs.ru.html','../strata.ru.html').replace('0.49 ·','04 ·')
      .replace(/^  #map .*$/gm,'').replace('Ветвь τ','Конформная граница')
      +nav.map((label,i)=>'<a href="#strata-'+(i+1)+'"><span>0'+(i+1)+'</span>'+label+'</a>').join('\n')+
      `</nav></aside><article>
       <div class="eyebrow">Математическая космология · Дополнение 04</div>
       <h1>Три порога для поля на конформной границе</h1>
       <p class="meta"><a href="phase-strata.md">Исходный текст</a> · <a href="phase-trace.ru.html">Базовая теорема</a> · <a href="#strata-9">Воспроизведение</a></p>`;
  }
  if(clocks){
    output=output.replace(/<title>.*?<\/title>/,'<title>Видимость сигнала по собственным часам · Ветвь τ</title>')
      .replace('../signs.ru.html','../clocks.ru.html').replace('0.49 ·','0.50 ·')
      .replace(/^  #map .*$/gm,'')
      .replace(/<h1>[\s\S]+$/, `<h1>Какую часть сигнала видит свободно падающий наблюдатель</h1>
    <p>В сферической модели Эйнштейна и скалярного поля два сообщения дают одинаковый ненулевой внешний сигнал за всё время наблюдения. Внутренний прибор различает сообщения по знаку. Для малых данных с полным охватом источника одна траектория позволяет восстановить весь профиль.</p>
    <p class="meta notice">Рабочее доказательство с внутренней проверкой при участии ИИ. Внешней рецензии нет. Приоритет не установлен. Начальная геометрия уже содержит горловину. Передача через отскок не доказана.</p>
    <p class="meta"><a href="#split">Пример</a> · <a href="#limit">Асимптотика</a> · <a href="#map">Обратная задача</a> · <a href="signs.ru.html#flow">Уравнения</a> · <a href="#run">Воспроизведение</a></p>`);
  }
  let count=0;
  for(const [i,[id,title]] of parts.entries()){
    const name=source(id);
    let text=fs.readFileSync(path.join(dir,name),'utf8').trim();
    const top=text.split('\n')[0].replace(/^# /,'');
    text=text.split('\n').slice(4).join('\n');
    const math=[];
    function formula(tex,block){
      const eq=tex.match(/\\tag\{([A-Z]?\d+[a-d]?)\}/);
      tex=tex.replace(/\\tag\{([A-Z]?\d+[a-d]?)\}/g,'\\qquad ($1)').trim();
      const chunks=[];
      let start=0;
      if(block&&!tex.includes('\\begin{')) for(const m of tex.matchAll(/,\s*\\qquad\s*/g)){
        const before=tex.slice(0,m.index);
        if(before.split('{').length!==before.split('}').length)continue;
        chunks.push(tex.slice(start,m.index+1));
        start=m.index+m[0].length;
      }
      chunks.push(tex.slice(start));
      const formula=chunks.map(part=>katex.renderToString(part,{output:'mathml',throwOnError:true,displayMode:block,strict:'ignore',trust:false})
        .replace(/<annotation[\s\S]*?<\/annotation>/g,'').replace(/<\/?semantics>/g,'')
        .replace(/<span[^>]*>/g,'').replace(/<\/span>/g,'')).join('');
      const item=block?'<div class="formula" tabindex="0"'+(eq?' id="'+id+'-eq-'+eq[1]+'"':'')+'>'+formula+'</div>':'<span class="inline">'+formula+'</span>';
      const token='ZZEQUATION'+math.push(item)+'ENDZZ';
      count++;
      return block?'\n\n'+token+'\n\n':token;
    }
    text=text.replace(/\$\$([\s\S]*?)\$\$/g,(_,tex)=>formula(tex,true)).replace(/\$([^$\n]+)\$/g,(_,tex)=>formula(tex,false));
    if(text.includes('$')) throw Error('unmatched dollar '+id);
    let body=marked.parse(text).replace(/<p>(ZZEQUATION\d+ENDZZ)<\/p>/g,'$1')
      .replace(/ZZEQUATION(\d+)ENDZZ/g,(_,n)=>math[n-1])
      .replace(/<table>/g,'<div class="table" tabindex="0"><table>').replace(/<\/table>/g,'</table></div>');
    let section=id==='map'?-1:0;
    body=body.replace(/<h3>/g,'<h4>').replace(/<\/h3>/g,'</h4>')
      .replace(/<h2>/g,()=>'<h3 id="'+id+'-'+(++section)+'">').replace(/<\/h2>/g,'</h3>');
    for(const [key] of parts) body=body.replaceAll('href="'+source(key)+'"','href="#'+key+'"');
    if(threshold)body=body.replaceAll('href="affine.md"','href="affine.ru.html"').replaceAll('href="affine-flux.md"','href="affine.ru.html#affine-flux"').replaceAll('href="crossing.md"','href="neck.ru.html#crossing"');
    if(affine)body=body.replaceAll('href="pressure-path.md"','href="tension.ru.html#pressure-path"').replaceAll('href="null-dichotomy.md"','href="reach.ru.html#null-dichotomy"').replaceAll('href="cosmic-edge.md"','href="cosmic-edge.ru.html"');
    if(neck) body=body.replace(/href="(pressure-path|pretrap|narrow|potential-bound|matter-end)\.md"/g,'href="tension.ru.html#$1"');
    if(neck||tension) body=body.replace(/href="(reach|second-end|null-dichotomy)\.md"/g,'href="reach.ru.html#$1"').replace(/href="(visibility|vacuum-anchor)\.md"/g,'href="visibility.ru.html#$1"');
    if(reach) body=body.replace(/href="(visibility|vacuum-anchor|closed-record)\.md"/g,'href="visibility.ru.html#$1"').replace(/href="(exchange|cosmic-record)\.md"/g,'href="exchange.ru.html#$1"').replace(/href="(cosmic-edge|interior-bound|phase-trace)\.md"/g,'href="$1.ru.html"');
    if(visibility) body=body.replace(/href="(visibility|two-poles|vacuum-anchor|closed-record)\.md"/g,'href="#$1"').replace(/href="(exchange|cosmic-record)\.md"/g,'href="exchange.ru.html#$1"').replaceAll('href="cosmic-edge.md"','href="cosmic-edge.ru.html"');
    if(exchange) body=body.replace(/href="(exchange|return-cost|equal-tail|cosmic-record)\.md"/g,'href="#$1"').replace(/href="(sensing|observer-time|signed-tail)\.md"/g,'href="sensing.ru.html#$1"').replace('href="scales.md"','href="scales.ru.html"').replaceAll('href="phase-trace.md"','href="phase-trace.ru.html"').replaceAll('href="cosmic-edge.md"','href="cosmic-edge.ru.html"');
    if(sensing) body=body.replace(/href="(sensing|observer-time|signed-tail)\.md"/g,'href="#$1"').replace(/href="(scales|scale-stability)\.md"/g,'href="scales.ru.html#$1"');
    if(exchange||sensing||scales) body=body.replace(/href="(logarithm|log-profile)\.md"/g,'href="logarithm.ru.html#$1"').replace('href="scale-stability.md"','href="#scale-stability-eq-S4"');
    if(exchange||sensing||scales||logarithm) body=body.replace(/href="(oscillations|edge-upper|edge-lower|edge-cost)\.md"/g,'href="oscillations.ru.html#$1"');
    if(exchange||sensing||scales||logarithm||oscillations||simultaneous||kottler||critical||dual||upper||saturation||coefficient||unique||bending||envelope||finite||fixed||boosted||nariai) body=body.replace(/href="(simultaneous|kottler|critical|dual|dual-cert|dual-ext|upper|saturation|coefficient|unique|curvature-budget|finite-bound|finite-energy|origin-bound|boosted-shell-draft|fixed-mass-draft|horizon-memory|silent-exterior|radar-limit)\.md"/g,'href="$1.ru.html"');
    if(strata||rigidity||memory||horizon) body=body.replace(/href="phase-(trace|strata|rigidity|memory)\.md"/g,'href="phase-$1.ru.html"');
    if(clocks) body=body.replace(/href="sign-(map|linear|data|flow|read|barrier|run|literature)\.md"/g,'href="signs.ru.html#$1"')
      .replaceAll('href="horizon-record.md"','href="signs.ru.html#linear"');
    output+='<section id="'+id+'"><div class="bar"><span class="eyebrow">'+String(i+1).padStart(2,'0')+' / '+title+'</span><a class="source" href="'+name+'">Markdown</a></div>\n<h2>'+top+'</h2>\n'+body+'<a class="top" href="#top">↑ К содержанию</a></section>\n';
  }
  output+='</article></main></body></html>\n';
  if(phase) output=output.replace('01 / Исключительные множества','Теорема и доказательство');
  const routes=require('../data/model-paths.json');
  output=output.replace(/href="\.\.\/([\w-]+)(\.ru)?\.html/g,(full,key,ru)=>
    routes[key] ? 'href="../'+routes[key]+(ru||'')+'.html' : full);
  fs.writeFileSync(path.join(dir,threshold?'threshold.ru.html':affine?'affine.ru.html':neck?'neck.ru.html':tension?'tension.ru.html':reach?'reach.ru.html':visibility?'visibility.ru.html':exchange?'exchange.ru.html':sensing?'sensing.ru.html':scales?'scales.ru.html':logarithm?'logarithm.ru.html':oscillations?'oscillations.ru.html':simultaneous?'simultaneous.ru.html':kottler?'kottler.ru.html':critical?'critical.ru.html':dual?dualKey+'.ru.html':upper?'upper.ru.html':saturation?'saturation.ru.html':coefficient?'coefficient.ru.html':unique?'unique.ru.html':bending?'curvature-budget.ru.html':envelope?'finite-bound.ru.html':finite?'finite-energy.ru.html':fixed?'fixed-mass-draft.ru.html':boosted?'boosted-shell-draft.ru.html':nariai?'nariai-energy.ru.html':origin?'origin-bound.ru.html':radar?'radar-limit.ru.html':interior?'interior-bound.ru.html':cosmic?'cosmic-edge.ru.html':collapse?'regular-collapse.ru.html':silent?'silent-exterior.ru.html':horizon?'horizon-memory.ru.html':memory?'phase-memory.ru.html':rigidity?'phase-rigidity.ru.html':strata?'phase-strata.ru.html':phase?'phase-trace.ru.html':clocks?'clocks.ru.html':'signs.ru.html'),output);
  console.log(parts.length,'sections,',count,'expressions');
}
build().catch(e=>{console.error(e);process.exitCode=1;});
