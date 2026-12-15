(() => {
  'use strict';
  const samples = window.radar57;
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'57');
  const val = k => Number(get(k).value);
  const put = (k,text) => {get(k).textContent=text;};
  const shown = num => String(num).replace('.',t(',','.')).replace('-','−');
  const fmt = (num,d) => shown(num.toFixed(d));
  const power = num => String(num).split('').map(c=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]).join('');
  const scientific = num => {
    const [m,e]=num.toExponential(3).split('e');
    return shown(m)+' × 10'+power(Number(e));
  };
  const pressed=(group,v)=>document.querySelectorAll('[data-'+group+']').forEach(b=>{
    b.setAttribute('aria-pressed',b.dataset[group]===String(v));
  });
  const colours = ['#8ce5bd','#ff8cbb','#bd9aff'];
  const [green,pink,purple]=colours, grey='#38383e';
  const start='<g font-family="monospace" font-size="13" fill="#cccdd5">';
  const label=(x,y,s,a='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+a+'">'+s+'</text>';
  const line=(x,y,r,v,c=grey,w=1)=>'<path d="M'+x+' '+y+' L'+r+' '+v+'" stroke="'+c+'" stroke-width="'+w+'"/>';
  const dot=(x,y,c,r=4.3)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="#050506" stroke-width="1.4"/>';
  const trace=(pts,c,w=2)=>'<polyline fill="none" stroke="'+c+'" stroke-width="'+w+'" points="'+pts.join(' ')+'"/>';



  const state={case:0,view:0};
  const finish=(k,html)=>{get(k).innerHTML=html+'</g>';};
  const note=(x,y,a)=>'<text fill="'+purple+'" font-size="14" x="'+x+'" y="'+y+'">'+a+'</text>';
  function frame(y0,y1,left,right,xLabels,d){
    const X=x=>74+448*(x-left)/(right-left),Y=y=>206-180*(y-y0)/(y1-y0);
    let s=start;
    for(let i=0;i<=4;i++){
      const v=y0+(y1-y0)*i/4;
      s+=line(74,Y(v),522,Y(v))+label(65,Y(v)+5,fmt(v,d),'end');
    }
    for(const [value,txt] of xLabels)s+=line(X(value),26,X(value),206)+label(X(value),232,txt);
    return {X,Y,s};
  }
  function render(){
    const critical=state.case===1;
    const family=samples[state.case], n=val('step'), row=family[n-5], [T,length,scaled,H,J,B]=row.stats;
    get('step').labels[0].textContent=critical?t('Параметр ε','Parameter ε'):t('Полуширина L','Half-width L');
    put('stepOut','1 / '+2**n);
    put('setup',critical?
      t('Полуширина остаётся равной 1/32. Уменьшение ε замедляет движение через окрестность r = 1, где функция F касается нуля.','The half-width stays fixed at 1/32. Smaller ε slows motion through the region around r = 1, where F touches zero.'):
      t('Уменьшаем полуширину захваченной области. Данные начальной сферы остаются теми же. Сравниваем произведение L на изменение поля с точным пределом.','Shrink the half-width while keeping the initial sphere parameters fixed. Compare L times the field change to its exact limiting bound.'));
    const metric=critical?1:2;
    put('metric',critical?t('Изменение поля |Δφ|','Field change |Δφ|'):t('Произведение L × |Δφ|','Product L × |Δφ|'));
    let {s,X,Y}=frame(critical?0:.31,critical?14:.39,5,13,[5,7,9,11,13].map(j=>[j,'1/'+2**j]),critical?1:2);
    const target=Math.SQRT2*Math.log((3+Math.sqrt(5))/4);
    if(!critical) s+=line(74,Y(target),522,Y(target),'#dddde7')+label(82,Y(target)-6,fmt(target,6),'start');
    const a=family.map((item,i)=>X(i+5)+','+Y(item.stats[metric]));
    s+='<polygon points="74,206 '+a.join(' ')+' 522,206" fill="'+green+'" opacity=".07"/>'+trace(a,green,2.5);
    for(let j=5;j<=13;j++){
      const y=Y(family[j-5].stats[metric]);
      if(j===n)s+=line(X(j),206,X(j),y,purple,2);
      s+=dot(X(j),y,j===n?purple:green,j===n?6:4);
    }
    finish('series',s);
    put('xaxis',critical?t('По горизонтали — ε. Сравниваются девять разных решений с одной шириной.','Horizontal axis shows ε. Nine solutions share the same width.'):
       t('По горизонтали — L. Светлая линия показывает теоретический предел для этого интервала радиусов.','Horizontal axis shows L. The light line is the analytic limit for this radius interval.'));
    put('fieldC',fmt(length,4));put('timeA',fmt(T,3));put('size','1 / '+Math.round(1/row.L));put('stretch',fmt(J,4));
    put('finding',critical?
      t('На этом участке |Δφ| = '+fmt(length,3)+'. Для всего семейства доказан логарифмический рост при ε → 0.','Here |Δφ| = '+fmt(length,3)+'. Logarithmic growth is proved for this family as ε → 0.'):
      t('L × |Δφ| = ','L × |Δφ| = ')+fmt(scaled,6)+t('. Отклонение от предела ','. Difference from the limit is ')+fmt(100*Math.abs(scaled/target-1),3)+' %.');
    put('trapC',scientific(Math.min(...row.edges.map(e=>e[1]))));put('peakA',fmt(B,6));
    put('params',critical?'Λ = Q² = 1/2 · A₀ = '+fmt(.0001,4):'Λ = 1 · Q = 0 · A₀ = 25/24');
    put('paramLabel',(critical?'ε':'L')+' = 1/'+2**n);
    put('profileHint',[
      t('Вклад на единицу радиуса умножен на L. Рядом с медленным участком даже небольшая скорость поля может дать большой суммарный сигнал.','Contribution per unit radius is scaled by L. A small field rate can accumulate a large signal where radial motion slows.'),
      t('Эта скорость показывает изменение поля за единицу собственного времени наблюдателя.','This rate measures the field change per unit of the observer’s proper time.'),
      t('Малая скорость уменьшения радиуса означает, что наблюдатель дольше остаётся у одной и той же сферы.','When radial contraction slows, the observer spends more time near the same areal radius.')
    ][state.view]);
    const col=[3,2,1][state.view];
    put('ylabel',['L × |dφ/dr|','|dφ/dτ|','−dr/dτ'][state.view]);
    const rs=critical?[1.1,1.05,1,.95,.9]:[2,1.75,1.5,1.25];
    const ymax=Math.max(...row.profile.map(a=>a[col]));
    const g=frame(0,ymax*1.09,rs[0],rs.at(-1),rs.map(r=>[r,shown(r)]),ymax<.1?3:2);
    const p=row.profile.map(a=>g.X(a[0])+','+g.Y(a[col]));
    const b=g.X(critical?1:1.5);
    finish('profile',g.s+line(b,26,b,206,purple,1.5)+note(b+7,17,critical?'r*':'V = 0')+
      '<polygon fill="'+green+'" opacity=".07" points="522,206 '+p.join(' ')+' 74,206"/>'+trace(p,green,2.5)+label(551,232,'r'));
  }
  function strain(){
    const h=val('budget')/100, limit=.5*Math.log((5/9)/(1-1/1.25**2));
    const r=s=>1/Math.sqrt(1-(5/9)*Math.exp(-2*Math.min(s,limit)));
    const c=s=>Math.SQRT2*(Math.acosh(1.5)-Math.acosh(r(s)));
    let {X,Y,s}=frame(0,.4,0,.32,[0,.08,.16,.24,.32].map(i=>[i,shown(i)]),1);
    const p=Array.from({length:161},(_,i)=>X(i/500)+','+Y(c(i/500)));
    s+=line(X(limit),26,X(limit),206,'#cfcfd7')+label(X(limit),17,'H* = '+fmt(limit,4));
    s+=trace(p,green,2.5)+line(X(h),Y(c(h)),X(h),206,purple,1.8)+dot(X(h),Y(c(h)),purple,6)+label(552,232,'H');
    finish('curve',s);put('budgetOut',fmt(h,2));put('limitC',fmt(c(h),6));
    put('rangeA',h===0?'∅':fmt(r(h),4)+' – '+fmt(1.5,1));
    put('limitHint',h===0?t('Ноль показан как предел H → 0.','Zero is shown as the limit H → 0.'):
      h<limit?t('В первую очередь выгодно задержаться у радиусов, близких к 1,5.','The largest gain comes from spending time at radii near 1.5.'):
      t('Использован весь доступный интервал радиусов от 1,25 до 1,5.','The full accessible interval from 1.25 to 1.5 contributes.'));
  }
  for(const group of ['case','view']){
    pressed(group,0);
    document.querySelectorAll('[data-'+group+']').forEach(b=>b.addEventListener('click',()=>{
      state[group]=Number(b.dataset[group]);pressed(group,state[group]);render();
    }));
  }
  get('step').addEventListener('input',render);
  get('budget').addEventListener('input',strain);
  render();strain();
})();
