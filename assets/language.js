(() => {
  'use strict';
  const link=document.querySelector('.languages a');
  if(!link)return;
  const sections=[...document.querySelectorAll('main section[id]')];
  const update=()=>{
    let hash=location.hash;
    if(!hash || !document.getElementById(hash.slice(1))){
      const bottom=scrollY+innerHeight>=document.documentElement.scrollHeight-2;
      const current=sections.filter(s=>{
        const r=s.getBoundingClientRect();
        return r.height>0 && r.top<=(bottom?innerHeight:innerHeight*.35);
      }).pop();
      hash=current && scrollY>80 ? '#'+current.id : '';
    }
    link.hash=hash;
  };
  update();
  addEventListener('hashchange',update);
  link.addEventListener('focus',update);
  link.addEventListener('pointerdown',update);
})();

// One catalogue for both languages. Relative links also work from a local archive.
(() => {
  'use strict';
  const tools=document.querySelector('.header-tools');
  if(!tools || typeof HTMLDialogElement==='undefined') return;
  const ru=document.documentElement.lang==='ru';
  const label=(r,e)=>ru?r:e;
  const suffix=ru?'.ru.html':'.html';
  const groups=[
 [
  "Идея и космология",
  "Idea and cosmology",
  [
   [
    "review",
    "Обзор исследований",
    "Research review"
   ],
   [
    "multiverse",
    "Дерево вселенных",
    "Tree of universes"
   ],
   [
    "assembly",
    "Порог коллапса",
    "Collapse threshold"
   ],
   [
    "memory",
    "Память поколений",
    "Memory across generations"
   ],
   [
    "limits",
    "Пределы моделей роста",
    "Limits on models of growth"
   ],
   [
    "evidence",
    "Проверка гипотезы",
    "Testing the hypothesis"
   ],
   [
    "sky",
    "Замкнутая Вселенная",
    "Closed universe"
   ],
   [
    "bounce",
    "Модель отскока",
    "Bounce model"
   ]
  ]
 ],
 [
  "Коллапс и отскок",
  "Collapse and bounce",
  [
   [
    "pocket",
    "Расширяющееся ядро",
    "Expanding core"
   ],
   [
    "balance",
    "Энергия расширения",
    "Energy of expansion"
   ],
   [
    "quantum",
    "Квантовый источник",
    "Quantum source"
   ],
   [
    "braiding",
    "Отскок из уравнений поля",
    "A bounce from field equations"
   ],
   [
    "expansion",
    "Расширение без конца",
    "Unbounded expansion"
   ],
   [
    "exterior",
    "Отскок за горизонтом",
    "A bounce behind the horizon"
   ],
   [
    "transition",
    "Свет через отскок",
    "Light through a bounce"
   ],
   [
    "parent",
    "Шар и внешняя область",
    "The ball and its exterior"
   ],
   [
    "precursor",
    "Прошлое начального шара",
    "The past of the initial ball"
   ],
   [
    "wall",
    "Динамика границы шара",
    "Dynamics at the edge"
   ],
   [
    "shear",
    "Устойчивость после отскока",
    "Stability after the bounce"
   ],
   [
    "vacuum",
    "Источник отскока",
    "What powers the bounce?"
   ],
   [
    "barrier",
    "Граница скалярной модели",
    "A limit on scalar fields"
   ],
   [
    "futures",
    "Два будущих одной истории",
    "Two futures, one history"
   ]
  ]
 ],
 [
  "Внутренний горизонт",
  "Inner horizon",
  [
   [
    "stability",
    "Устойчивость горизонта",
    "Horizon stability"
   ],
   [
    "coupled",
    "Встречный поток",
    "Opposing flux"
   ],
   [
    "tails",
    "Позднее излучение",
    "Late-time radiation"
   ],
   [
    "nonlinear",
    "Нелинейная динамика",
    "Nonlinear dynamics"
   ],
   [
    "weak",
    "Чтение за горизонтом",
    "Beyond the horizon"
   ],
   [
    "relay",
    "Путь сквозь горизонт",
    "Across the horizon"
   ],
   [
    "charge",
    "Заряд и коллапс",
    "Charge and collapse"
   ],
   [
    "bridge",
    "Бит в чёрной дыре",
    "A bit inside a black hole"
   ]
  ]
 ],
 [
  "Сигнал и приёмник",
  "Signal and detector",
  [
   [
    "bit",
    "Сигнал через отскок",
    "Signal through the bounce"
   ],
   [
    "transit",
    "От записи до приёма",
    "From source to detector"
   ],
   [
    "branch",
    "Окно чтения",
    "Readout window"
   ],
   [
    "pulse",
    "Запись в кривизне",
    "A record in curvature"
   ],
   [
    "energy",
    "Условия на энергию",
    "Energy conditions"
   ],
   [
    "channel",
    "Квантовый приём",
    "Quantum detection"
   ],
   [
    "proof",
    "Пределы передачи",
    "Transmission limits"
   ],
   [
    "loaded",
    "Гравитация сигнала",
    "Gravity of the signal"
   ],
   [
    "freeze",
    "Позднее чтение",
    "Late readout"
   ],
   [
    "kinetic",
    "Энергия записи",
    "Energy along the signal path"
   ],
   [
    "writer",
    "Бит с видимого среза",
    "A bit from a visible region"
   ],
   [
    "receiver",
    "Чтение после отскока",
    "Reading after the bounce"
   ],
   [
    "difference",
    "Два отсчёта одного бита",
    "Two readings of one bit"
   ],
   [
    "raycone",
    "Сигнал и часы",
    "Signal and clock"
   ],
   [
    "comoving",
    "Свободные датчики",
    "Free-falling sensors"
   ],
   [
    "margin",
    "Цена чтения бита",
    "The cost of reading a bit"
   ],
   [
    "meter",
    "От волны до показания",
    "From wave to readout"
   ],
   [
    "budget",
    "Энергия одного бита",
    "Energy for one bit"
   ],
   [
    "sharing",
    "Кто прочтёт бит",
    "Who can read the bit?"
   ],
   [
    "signs",
    "Сигнал и гравитация",
    "Signal and gravity"
   ],
   [
    "clocks",
    "Скрытый бит",
    "Hidden bit"
   ],
   [
    "readout",
    "Бит у горизонта",
    "A bit at the horizon"
   ],
   [
    "silent",
    "Волна и эхо",
    "Pulse and echo"
   ]
  ]
 ],
 [
  "Свет квазаров",
  "Quasar light",
  [
   [
    "quasar",
    "Атлас квазаров",
    "Quasar atlas"
   ],
   [
    "lag",
    "Оптика и рентген",
    "Optical and X-ray data"
   ],
   [
    "stokes",
    "Поляризация 3C 273",
    "3C 273 polarisation"
   ],
   [
    "chromatic",
    "Пять полос 3C 273",
    "Five bands of 3C 273"
   ],
   [
    "colours",
    "Калибровка 3C 273",
    "Calibrating 3C 273"
   ],
   [
    "calibration",
    "3C 273 по сериям наблюдений",
    "3C 273 by observing run"
   ],
   [
    "rapid",
    "83 секунды у 3C 273",
    "83 seconds at 3C 273"
   ],
   [
    "palette",
    "Пределы сигнала 3C 273",
    "Signal limits for 3C 273"
   ],
   [
    "sectors",
    "Суточный ритм 3C 273",
    "A daily cycle in 3C 273"
   ],
   [
    "pixels",
    "Снимки 3C 273",
    "Images of 3C 273"
   ],
   [
    "controls",
    "Соседи 3C 273",
    "Neighbours of 3C 273"
   ],
   [
    "holdout",
    "Проверка фазы",
    "Testing the phase"
   ],
   [
    "forecast",
    "Пределы модуляции 3C 273",
    "Modulation limits for 3C 273"
   ],
   [
    "codeword",
    "Код в свете 3C 273",
    "A code in the light of 3C 273"
   ],
   [
    "continuous",
    "Любая фаза кода",
    "Any code phase"
   ],
   [
    "robust",
    "3C 273. Проверка по знакам",
    "3C 273 sign test"
   ],
   [
    "reactivation",
    "Возврат широких линий",
    "Broad lines return"
   ],
   [
    "dawn",
    "Рост первых квазаров",
    "How early quasars grew"
   ],
   [
    "feeding",
    "До видимой вспышки",
    "Before the visible episode"
   ],
   [
    "epochs",
    "После третьего спектра",
    "After the third spectrum"
   ],
   [
    "dust",
    "Один проход облака?",
    "A single passing cloud?"
   ],
   [
    "infrared",
    "Четыре полосы света",
    "Four bands of light"
   ],
   [
    "reverb",
    "Эхо в инфракрасном свете",
    "An infrared echo"
   ],
   [
    "clockwork",
    "Поиск общего периода",
    "A search for a common period"
   ],
   [
    "echoatlas",
    "Атлас инфракрасного эха",
    "Infrared echo atlas"
   ],
   [
    "six",
    "Шесть активных ядер",
    "Six active nuclei"
   ],
   [
    "response",
    "Проверка эха J0209",
    "Testing the echo of J0209"
   ],
   [
    "predictive",
    "Снимки J0209",
    "J0209 in the original frames"
   ],
   [
    "peers",
    "J0209 и 40 ядер",
    "J0209 and 40 nuclei"
   ],
   [
    "selection",
    "Слабые состояния квазаров",
    "Faint quasar states"
   ],
   [
    "blends",
    "Где выросла яркость",
    "Where did the light increase?"
   ]
  ]
 ],
 [
  "Пределы поля",
  "Field limits",
  [
   [
    "endpoints",
    "Что остаётся на границе",
    "What survives at the boundary"
   ],
   [
    "conformal-phases/index",
    "Разделение фаз на границе",
    "Phase separation at the boundary"
   ],
   [
    "strata",
    "Три порога поля",
    "Three field thresholds"
   ],
   [
    "exchange",
    "Запись в поле",
    "Field memory"
   ],
   [
    "visibility",
    "Видимость сигнала",
    "Signal visibility"
   ],
   [
    "sensing",
    "Чтение знака",
    "Reading the sign"
   ],
   [
    "scales",
    "Площадь и поле",
    "Area and field"
   ]
  ]
 ],
 [
  "Геометрия коллапса",
  "Geometry of collapse",
  [
   [
    "formation",
    "Рождение чёрной дыры",
    "Black hole formation"
   ],
   [
    "cosmic",
    "Коллапс и расширение",
    "Collapse and expansion"
   ],
   [
    "interior",
    "Поле в ловушке",
    "Inside a trapped sphere"
   ],
   [
    "radar",
    "Размер и сигнал",
    "Size and signal"
   ],
   [
    "origin",
    "Поле при коллапсе",
    "Field variation in collapse"
   ],
   [
    "nariai",
    "Энергия коллапса",
    "Energy in collapse"
   ],
   [
    "finite",
    "Порог энергии",
    "Energy threshold"
   ],
   [
    "bending",
    "Кривизна среза",
    "Initial curvature"
   ],
   [
    "coefficient",
    "Вариация поля",
    "Field variation"
   ],
   [
    "sharp",
    "Профиль энергии",
    "Energy profile"
   ],
   [
    "dual",
    "Тонкая оболочка",
    "Thin shell"
   ],
   [
    "critical",
    "Порог приливов",
    "Tidal threshold"
   ],
   [
    "kottler",
    "Коллапс при Λ > 0",
    "Collapse with Λ > 0"
   ],
   [
    "simultaneous",
    "Два предела коллапса",
    "Two limits in collapse"
   ],
   [
    "oscillations",
    "Геометрия на пределе",
    "Geometry at the limit"
   ],
   [
    "logarithm",
    "Сближение горизонтов",
    "Converging horizons"
   ],
   [
    "reach",
    "Предел связи",
    "Communication limits"
   ]
  ]
 ],
 [
  "Пределы передачи",
  "Limits on transmission",
  [
   [
    "tension",
    "Условия передачи знака",
    "Conditions for sign transmission"
   ],
   [
    "neck",
    "Образование горловины",
    "Formation of a neck"
   ],
   [
    "affine",
    "Радиус захваченной сферы",
    "Radius of a trapped sphere"
   ],
   [
    "threshold",
    "Порог начальной массы",
    "Initial mass threshold"
   ]
  ]
 ]
];
  const home=[
    ['index','Эксперимент','Experiment'],
    ['index#results','Итоги','Findings'],
    ['atlas','Атлас эссе','Model essays'],
    ['library','Библиотека','Library'],
    ['bounce#lab','Расчёты','Calculations'],
    ['bounce#sources','Источники','Sources']
  ];
  // The site root and explicit index.html identify the same document.
  const pageName=path=>path.split('/').pop() || 'index'+suffix;
  const page=pageName(location.pathname);
  const item=([key,r,e])=>{
    const [name,id]=key.split('#');
    const file='../../'+(window.branchModelPaths[name] || name)+suffix;
    const hash=id?'#'+id:'';
    const url=pageName(file)===page && hash?hash:file+hash;
    return '<a href="'+url+'">'+label(r,e)+'</a>';
  };
  const title=label('Модели по темам','Models by topic');
  const picker=document.createElement('dialog');
  picker.id='model-picker';
  picker.setAttribute('aria-labelledby','picker-title');
  picker.innerHTML=`
    <div class="picker-title">
      <h2 id="picker-title">${title}</h2>
      <button class="icon picker-close" type="button" autofocus aria-label="${label('Закрыть','Close')}">
        <svg viewBox="0 0 24 24" aria-hidden="true"><path d="M6 6l12 12M18 6L6 18"/></svg>
      </button>
    </div>
    <div class="picker-groups" role="navigation" aria-label="${title}">
      ${groups.map(([r,e,items])=>`<div><h3>${label(r,e)}</h3>${items.map(item).join('')}</div>`).join('')}
    </div>
    <div class="picker-home" role="navigation" aria-label="${label('Главная','Home')}">${home.map(item).join('')}</div>`;
  const toolsRow=document.createElement("div");
  toolsRow.className='picker-filter';
  const search=document.createElement("input");
  search.type='search';
  search.placeholder=label('Найти модель…','Find a model…');
  search.setAttribute('aria-label',search.placeholder);
  const count=document.createElement('output');
  const listings=Array.from(picker.querySelectorAll('.picker-groups>div'));
  const filter=()=>{
    const query=search.value.toLowerCase().trim();
    let total=0;
    listings.forEach((section,i)=>{
      let active=false;
      section.querySelectorAll("a").forEach((a,j)=>{
        const match=[groups[i][0],groups[i][1],...groups[i][2][j]].join(' ').toLowerCase().includes(query);
        a.hidden=!match;
        if(match){active=true;total++}
      });
      section.hidden=!active
    });
    count.textContent=String(total)+' / '+picker.querySelectorAll('.picker-groups a').length
  };
  search.oninput=filter;
  toolsRow.append(search,count);
  const homeLinks=picker.querySelector('.picker-home');
  picker.querySelector('.picker-title').after(toolsRow,homeLinks);
  document.body.append(picker);
  const trigger=document.createElement('button');
  trigger.type='button';
  trigger.className='model-switch';
  trigger.textContent=label('Модели','Models');
  tools.prepend(trigger);

  function openPicker() {
    const active=document.querySelector('#nav a[aria-current]');
    const target=location.hash && document.getElementById(location.hash.slice(1));
    const section=target && target.closest('section[id]');
    const hash=active ? active.hash : section ? '#'+section.id : location.hash;
    const entries=[...picker.querySelectorAll('a')];
    const local=entries.filter(a=>a.pathname===location.pathname);
    const current=local.find(a=>a.hash===hash) || local.find(a=>!a.hash) || local[0];
    for(const a of entries){
      if(a===current) a.setAttribute('aria-current',a.hash?'location':'page');
      else a.removeAttribute('aria-current');
    }
    search.value='';filter();picker.showModal();
    picker.scrollTop=0;
  }
  for(const button of document.querySelectorAll('.model-switch, .model-all')){
    button.setAttribute('aria-controls',picker.id);
    button.setAttribute('aria-haspopup','dialog');
    button.addEventListener('click',openPicker);
    button.hidden=false;
  }
  picker.addEventListener('click',event=>{
    if(event.target.closest('a, .picker-close') && !event.ctrlKey && !event.metaKey) picker.close();
    if(event.target!==picker) return;
    const bounds=picker.getBoundingClientRect();
    const {clientX:x,clientY:y}=event;
    if(x<bounds.left || x>bounds.right || y<bounds.top || y>bounds.bottom) picker.close();
  });
})();

(() => {
  const ru=document.documentElement.lang==='ru',suffix=ru?'.ru.html':'.html';
  const link=document.querySelector('[data-phases]');
  if(link){
    const a=document.createElement('a');
    a.href='../../conformal-phases/index'+suffix;
    a.textContent=ru?'Модель границы ↗':'Boundary model ↗';
    link.after(a)
  }
  const picker=document.querySelector('.picker-home');
  if(!picker)return;
  const page=location.pathname.split('/').pop().replace(suffix,'');
  const essay=document.createElement('a');
  essay.href='../../atlas'+suffix+'#m-'+page;
  essay.textContent=ru?'Эссе об этой модели ↗':'Essay on this model ↗';
  picker.prepend(essay);
})();
