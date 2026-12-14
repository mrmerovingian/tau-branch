(() => {
  'use strict';
  const link=document.querySelector('.languages a');
  if(!link)return;
  const sections=[...document.querySelectorAll('main section[id]')];
  const update=()=>{
    let hash=location.hash;
    if(!hash || !document.getElementById(hash.slice(1))){
      const current=sections.filter(s=>s.getBoundingClientRect().top<=innerHeight*.35).pop();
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
    ['Коллапс и отскок','Collapse and bounce',[
      ['pocket','Расширяющееся ядро','Expanding core'],
      ['assembly','Порог коллапса','Collapse threshold'],
      ['bridge','Бит в чёрной дыре','A bit inside a black hole'],
      ['charge','Заряд и коллапс','Charge and collapse'],
      ['sky','Замкнутая Вселенная','Closed universe']
    ]],
    ['Передача бита','Sending one bit',[
      ['bit','Сигнал через отскок','Signal through the bounce'],
      ['transit','От записи до приёма','From source to detector'],
      ['branch','Окно чтения','Readout window'],
      ['pulse','Запись в кривизне','A record in curvature'],
      ['energy','Условия на энергию','Energy conditions'],
      ['channel','Квантовый приём','Quantum detection'],
      ['proof','Пределы передачи','Transmission limits']
    ]],
    ['Внутренний горизонт','Inner horizon',[
      ['stability','Устойчивость горизонта','Horizon stability'],
      ['coupled','Встречный поток','Opposing flux'],
      ['tails','Позднее излучение','Late-time radiation'],
      ['nonlinear','Нелинейная динамика','Nonlinear dynamics'],
      ['weak','Чтение за горизонтом','Beyond the horizon']
    ]],
    ['Память и проверка','Memory and evidence',[
      ['multiverse','Дерево вселенных','Tree of universes'],
      ['memory','Память поколений','Memory across generations'],
      ['memory#observations','Наблюдения 3C 273','3C 273 observations'],
      ['evidence','Проверка гипотезы','Testing the hypothesis'],
      ['review','Обзор исследований','Research review']
    ]]
  ];
  const home=[
    ['index#model','Отскок','Bounce'],
    ['index#models','Обзор моделей','Overview'],
    ['index#idea','Гипотеза','Hypothesis'],
    ['index#lab','Расчёты','Calculations'],
    ['index#sources','Источники','Sources']
  ];
  // The site root and explicit index.html identify the same document.
  const pageName=path=>path.split('/').pop() || 'index'+suffix;
  const page=pageName(location.pathname);
  const item=([key,r,e])=>{
    const [name,id]=key.split('#');
    const file=name+suffix;
    const hash=id?'#'+id:'';
    const url=file===page && hash?hash:file+hash;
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
    const local=entries.filter(a=>pageName(a.pathname)===page);
    const current=local.find(a=>a.hash===hash) || local.find(a=>!a.hash) || local[0];
    for(const a of entries){
      if(a===current) a.setAttribute('aria-current',a.hash?'location':'page');
      else a.removeAttribute('aria-current');
    }
    picker.showModal();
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
