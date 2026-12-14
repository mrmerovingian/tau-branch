(() => {
  'use strict';
  const $=id=>document.getElementById(id),ru=document.documentElement.lang==='ru',T=(e,r)=>ru?r:e;
  const set=(id,t)=>{$(id).textContent=t;};
  const fmt=(v,n=2)=>v.toLocaleString(ru?'ru-RU':'en-US',{maximumFractionDigits:n});
  const solar=x=>fmt(x/1e6,2)+T(' M',' млн');
  const millions=x=>fmt(x/1e6,2)+T(' million',' млн');
  const hours=x=>fmt(x/3600,3)+T(' h',' ч');
  const pct=x=>fmt(x*100,3)+'%';
  const au=T(' AU',' а.е.');
  const canvas=$('accretion'),c=canvas.getContext('2d'),sim=window.assembly;
  let w,h,m,zoom=1,yaw=-.22,pitch=.31,drag=null,playing=false,last=0,frame=33,voidPhase=0;
  const name=[
    T('01 · Gathering matter','01 · Сбор вещества'),
    T('02 · Support limit','02 · Предел поддержки'),
    T('03 · Free fall','03 · Свободное падение'),
    T('04 · Horizon inside the sphere','04 · Горизонт внутри сферы'),
    T('05 · Surface inside the horizon','05 · Поверхность под горизонтом'),
    T('06 · Singular limit','06 · Сингулярный предел'),
    T('Hypothesis · A new region','Гипотеза · Новая область')];
  const story=[
    T('The network grows from incoming material. Converting matter into new devices adds no mass by itself.','Сеть растёт за счёт притока вещества. Перестройка материи в новые устройства сама по себе массу не увеличивает.'),
    T('Central pressure reaches the chosen limit. We assume a prearranged switch to free fall.','Центральное давление достигает заданного предела. По условию сеть согласованно отключает поддержку.'),
    T('The sphere shrinks at fixed total mass. Its density increases. The centre can still send a signal outside.','Сфера сжимается при постоянной массе. Плотность растёт. Из центра ещё можно передать сигнал наружу.'),
    T('The event horizon starts at the centre and moves through the infalling matter. No signal from the centre escapes.','Горизонт событий возникает в центре и проходит сквозь падающее вещество. Сигнал из центра уже не выйдет наружу.'),
    T('Matter is inside the horizon. The cutaway follows its contraction. The outer ring marks the horizon.','Вещество внутри горизонта. В разрезе видно дальнейшее сжатие. Внешнее кольцо отмечает горизонт.'),
    T('All shells tend to zero radius and curvature diverges. The classical calculation stops here.','Радиусы всех слоёв стремятся к нулю, кривизна расходится. Здесь заканчивается классический расчёт.'),
    T('In the proposed scenario the mind leaves its original spacetime and grows in a new, unbounded region. No physical transition law is known here.','По гипотезе разум отделяется от исходного пространства-времени и растёт в новой безграничной области. Закон такого перехода не установлен.')];
  function scene(){
    c.clearRect(0,0,w,h);
    window.drawAssembly(c,w,h,m,frame,yaw,pitch,zoom,voidPhase);
  }
  function display(){
    const i=voidPhase?6:frame<40?0:frame===40?1:frame<66?2:frame<82?3:frame<100?4:5;
    const a=sim.stage(m,frame),growth=frame<=40;
    $('epoch').value=frame;
    set('phaseName',name[i]);set('story',story[i]);$('phaseName').classList.toggle('hypothesis',!!voidPhase);
    $('key').hidden=!!voidPhase;
    set('mass',voidPhase?'—':solar(growth?a.mass:m.M_solar));
    set('r',voidPhase?'—':growth?fmt(m.R_AU):i===5?'→ 0':fmt(a.radius,a.radius<.01?7:3));
    set('compact',voidPhase?'—':i===5?'→ ∞':fmt(growth?a.compactness:a.criticality,growth&&a.compactness<.001?6:4));
    set('timeValue',voidPhase?T('Outside the model','За пределами модели'):growth?
        fmt(a.years/1e6,2)+T(' Myr',' млн лет'):hours(a.seconds));
    set('timeUnits',voidPhase?T('No physical scale','Масштаб не задан'):growth?
        T('Assembly · distant clock','Сборка · удалённые часы'):T('Free fall · proper time','Падение · собственное время'));
    set('void',voidPhase?T('Return to calculation','К расчёту'):T('Hypothesis · Into the void ↗','Гипотеза · Выход в пустоту ↗'));
    set('play',playing?T('Pause','Пауза'):frame===100?T('Replay','Сначала'):T('Play','Запустить'));
    for(const b of $('phases').children)b.setAttribute('aria-current',String(!voidPhase&&+b.dataset.f===([0,40,40,66,82,100][i])));
    scene();
  }
  function plot(){
    const pts=Array.from({length:121},(_,i)=>sim.stage(m,i/3));
    const xTicks=[0,.25,.5,.75,1].map(x=>[x,Math.round(x*100)]),yTicks=[0,.5,1].map(x=>[x,fmt(x,1)]);
    const g=window.tauAxes('growthChart',[0,1],[0,1.04],xTicks,yTicks,'%',42);
    g.paint(pts.map((a,i)=>[i/120,a.mass/m.M_solar]),'#8ce5bd',2);
    g.paint(pts.map((a,i)=>[i/120,a.loss/m.M_solar]),'#bd9aff',2);
  }
  function arrival(){
    const delay=+$('latency').value,r=sim.receiver(m,delay),sec=x=>fmt(x,3)+T(' s',' с');
    set('latencyVal',sec(delay));
    set('windowText',T('If emission begins as the surface crosses the horizon, the centre has ','Если первый луч отправлен при пересечении горизонта поверхностью, после его прихода у центра остаётся ')+sec(r.available)+
        T(' after the first ray arrives. ',' до сингулярности. ')+(r.allowed?
        T('For processing to finish, the pulse must last less than ','Чтобы успеть обработать запись, нужно передавать импульс меньше ')+sec(r.send)+
        T(' at the surface. Its duration at the centre must be below ',' по часам поверхности. В центре его длительность должна быть меньше ')+sec(r.receive)+'.':
        T('Even an instantaneous signal leaves too little time for processing.','Даже при мгновенной передаче времени на обработку не хватит.')));
  }
  function calculate(){
    const fall=$('power').value==='fall';
    m=sim.model(+$('R').value,+$('w').value/1000,+$('lambda').value/1000,+$('eta').value/100);
    if(fall)m=sim.fall(m);
    const y=Math.sqrt(1-m.C),ang=Math.asin(Math.sqrt(m.C)),y0=Math.sqrt(1-m.C*1e6/m.M_solar);
    const maxEff=1-y;
    $('eta').disabled=fall;
    set('eval',fall?pct(1-y0)+' → '+pct(maxEff):pct(m.eta));
    set('Rval',fmt(m.R_AU)+au);set('wval',pct(m.w));set('lval',pct(m.lambda));
    set('critical',solar(m.M_solar));set('rs',fmt(m.Rs_AU,3)+au);set('duration',fmt(m.growth_years/1e6,2)+T(' Myr',' млн лет'));
    set('budget',T('The seed has one million solar masses. Over the assembly interval (0–100%), the system receives ','Начальная масса — миллион солнечных. За время сборки (0–100 %) поступает ')+millions(m.inflow_solar)+
      T(' solar masses. Emitted energy accounts for ',' солнечных масс. Энергия излучения эквивалентна ')+millions(m.radiated_solar)+T(' solar masses.',' солнечных масс.'));
    const ratio=m.lambda/y;
    set('heating',T('Local effective temperature at the threshold is ','Локальная эффективная температура на пороге составляет ')+fmt(m.T_K,0)+
      T(' K. The ratio of radiative acceleration to gravity is ',' К. Отношение ускорения из-за излучения к гравитационному равно ')+fmt(ratio,4)+'. '+
      (ratio>=1?T('An exposed, static ionised hydrogen layer would be at or above its local Eddington limit.','Для открытого слоя ионизованного водорода достигнут или превышен местный предел Эддингтона.'):
       T('The ability of the network to function in these conditions is unknown.','Возможность работы сети в этих условиях не установлена.')));
    const aT=-(m.lambda/(1-y0))*Math.log1p(-Math.sqrt(1-y0*y0));
    set('caveat',fall?
      T('Infall alone gives a variable efficiency. The initial Thomson depth in a free-fall estimate is ','При одном лишь падении эффективность меняется. Начальная оптическая толщина по Томсону в приближении свободного падения равна ')+fmt(aT,3)+'. '+
       (aT>=1?T('The transparent-flow approximation fails.','Приближение прозрачного притока нарушается.'):T('This estimate omits the response of the inflow to radiation.','Реакция потока на излучение здесь не учитывается.')):
      T('Infall releases at most ','Падение до поверхности даёт от ')+pct(1-y0)+T(' initially and ',' в начале до ')+pct(maxEff)+T(' at the threshold. The prescribed efficiency needs an additional source during at least part of the growth.',' на пороге. Для заданной эффективности хотя бы часть времени нужен дополнительный источник энергии.'));
    const balance=sim.budget(m);
    set('restMass',balance.deficit>0?
      T('If the final local energy density covers the retained rest mass, at least ','Если локальная энергия в конце покрывает энергию покоя оставшегося вещества, минимум ')+pct(balance.deficit)+
      T(' of the incoming rest mass must be lost or converted. Retaining all of it requires a mean efficiency at most ',' поступившей массы покоя нужно потерять или преобразовать. Для сохранения всей массы покоя средняя эффективность не может превышать ')+pct(balance.etaLimit)+'.':
      T('The incoming rest mass is below the final proper energy divided by c². This necessary check alone cannot establish equilibrium.','Масса покоя притока меньше конечной энергии в собственном объёме, делённой на c². Одного этого условия недостаточно для равновесия.'));
    const angle=Math.PI-4*ang;
    set('roundtrip',hours(m.end_s/Math.PI*(angle+Math.sin(angle))));set('birth',hours(m.center_s));
    set('cross',hours(m.surface_s));set('deadline',hours(m.signal_s));set('end',hours(m.end_s));
    set('interval',T('After the surface crosses the horizon, the remaining time to the singular limit is ','После пересечения горизонта поверхностью до сингулярного предела остаётся ')+fmt(m.remaining_s/60,2)+T(' min.',' мин.'));
    arrival();display();plot();
  }
  function resize(){
    w=canvas.clientWidth;h=canvas.clientHeight;const d=Math.min(2,devicePixelRatio||1);
    canvas.width=w*d;canvas.height=h*d;c.setTransform(d,0,0,d,0,0);scene();plot();
  }
  function seek(v){playing=false;voidPhase=0;frame=v;display();}
  function tick(now){
    if(!playing)return;
    const dt=Math.min(.09,(now-last)/1000);last=now;
    if(voidPhase){
      voidPhase=Math.min(1,voidPhase+dt/3);
      if(voidPhase===1)playing=false;
    } else {
      frame=Math.min(100,frame+dt*5.5);
      if(frame===100)playing=false;
    }
    display();if(playing)requestAnimationFrame(tick);
  }
  $('play').onclick=()=>{
    if(playing){playing=false;display();return;}
    if(frame===100||voidPhase||frame===33)seek(0);
    last=performance.now();playing=true;display();requestAnimationFrame(tick);
  };
  $('void').onclick=()=>{
    if(voidPhase){seek(100);return;}
    frame=100;voidPhase=.01;const running=playing;playing=true;last=performance.now();
    display();if(!running)requestAnimationFrame(tick);
  };
  $('latency').oninput=arrival;
  $('epoch').oninput=e=>seek(+e.target.value);
  for(const b of $('phases').children)b.onclick=()=>seek(+b.dataset.f);
  for(const id of ['R','w','eta','lambda','power'])$(id).oninput=calculate;
  $('defaults').onclick=()=>{
    for(const id of ['R','w','eta','lambda','latency'])$(id).value=$(id).defaultValue;
    $('power').value='constant';calculate();
  };
  $('resetView').onclick=()=>{zoom=1;yaw=-.22;pitch=.31;scene();};
  $('larger').onclick=()=>{zoom=Math.min(zoom*1.24,3.5);scene();};
  $('smaller').onclick=()=>{zoom=Math.max(zoom/1.24,.48);scene();};
  canvas.onpointerdown=e=>{drag=[yaw,pitch,e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId);};
  canvas.onpointermove=e=>{if(drag){yaw=drag[0]+(e.clientX-drag[2])*.008;pitch=drag[1]+(e.clientY-drag[3])*.008;scene();}};
  canvas.onpointerup=canvas.onpointercancel=()=>{drag=null;};
  canvas.onkeydown=e=>{
    if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','Home'].includes(e.key))return;
    e.preventDefault();if(e.key==='Home')$('resetView').click();
    yaw+=(Number(e.key==='ArrowRight')-Number(e.key==='ArrowLeft'))*.12;
    pitch+=(Number(e.key==='ArrowDown')-Number(e.key==='ArrowUp'))*.12;scene();
  };
  w=canvas.clientWidth;h=canvas.clientHeight;calculate();resize();
  new ResizeObserver(resize).observe(canvas);addEventListener('resize',plot);
})();
