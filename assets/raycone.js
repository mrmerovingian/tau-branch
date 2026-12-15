(() => {
  'use strict';
  const el=id=>document.getElementById(id);
  const val=id=>el(id).value;
  const put=(id,s)=>{el(id).textContent=s;};
  const t=(ru,en)=>document.documentElement.lang==='ru'?ru:en;
  const fmt=(x,d=2)=>Number(x).toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(v,d=0)=>v.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',violet='#bd9cff',pink='#ff88bf',white='#efeff2';
  function listen(fn,...ids){
    ids.forEach(id=>el(id).addEventListener(el(id).tagName==='SELECT'?'change':'input',fn));
    addEventListener('resize',fn);fn();
  }
  const report=(id,x,nums,caption)=>{
    put(id+'Value',x);put(id+'Note',caption);
    nums.forEach((n,i)=>put(id+'N'+i,n));
  };
  const span=(a,b,n,d=1)=>ticks(Array.from({length:n+1},(_,i)=>a+i*(b-a)/n),d);
  const small=id=>el(id).clientWidth<460;
  const pc=(x,d=1)=>fmt(100*x,d)+' %';
  const days=t(' сут',' d');
  const hline=(g,a,b,y,c=white)=>g.paint([[a,y],[b,y]],c,1,[4,4]);

  const d=window.rayconeData,clock=d['readout-front'];
  const settings=Array.from(new Set(clock.map(q=>q.pico)));
  function front(){
    const id='front41',c=id+'Plot',b=settings[+val('offset41')],com=val('ruler41')==='com';
    const rows=clock.filter(q=>q.pico===b).slice(60),i=+val('read41'),r=rows[i];
    const f=q=>com ? .125-q.I : q.front;
    const top=Math.max(1.1,Math.ceil(Math.max(...rows.map(f))*5.3)/5);
    const bottom=com?-.33:-.21;
    const g=tauAxes(c,[0,40],[bottom,top],(small(c)?[0,20,40]:[0,10,20,30,40]).map(j=>[j,fmt(rows[j].s,3)]),
      top<1.3?ticks([0,.25,.5,.75,1],2):span(0,top,4,1),'s',47);
    const ref=com?-.25:-.125;
    for(const [l,h] of [[ref-1/32,ref+1/32],[11/32,30/32]])g.paint([[0,l],[40,l],[40,h],[0,h]],'#bd9cff38',0);
    hline(g,0,40,30/32);g.paint(rows.map((q,j)=>[j,q.s-1]),pink,1.8,[6,4]);
    g.paint(rows.map((q,j)=>[j,f(q)]),green,2.4);g.marker(i);g.dot(i,f(r),green);
    put('offset41Out',b);put('read41Out',fmt(r.s,5));
    let msg;
    if(com)msg=t('Опора перенесена к x = −¼. При b × 10¹² от 162 до 280 она остаётся перед волной. Отклик второго датчика пока неизвестен.','The reference moves to x = −¼. For b × 10¹² from 162 to 280 it stays ahead of the wave. The second sensor response remains unknown.');
    else if(!b)msg=t('Контроль без включения. Граница совпадает с розовой линией.','No switching cost. The boundary follows the pink line.');
    else if(r.gap>0)msg=t('Все выбранные точки перед волной. Показания не различают два знака.','Every selected position is ahead of the wave. Readings cannot distinguish the signs.');
    else msg=t('Граница не охватывает все точки. Этого недостаточно для вывода об успешном чтении.','The boundary does not enclose every position. Successful readout does not follow.');
    report(id,fmt(f(r),4),[fmt(r.c/r.Z,5),fmt(30/32,4),fmt(f(r)-30/32,4)],msg);
  }
  function beam(){
    const id='beam41',c=id+'Plot',a=+val('signal41'),mode=val('mode41'),rows=d.raycone.filter(q=>q.amp===a);
    const r=rows[+val('ray41')],grid=d['raycone-grid'].find(x=>x.amp===a&&x.m===128);
    let keys=['chi','chi29'],factor=1000,lo=0,hi=1.3,caption=t('В середине — зелёная линия, у внешнего края — фиолетовая. Знак поля меняется вместе со знаком посылки.','Green follows the midpoint and violet the outer part of the pulse. Reversing the input reverses the field.');
    if(mode==='speed'){
      keys=['speed','speed29','fast'];factor=1;lo=.99;hi=grid.fast<=1.01?1.01:grid.fast*1.03;
      caption=t('Зелёный — середина, фиолетовый — внешний луч, розовый — максимум по оболочке. Скорость света равна 1.','Green is the midpoint, violet the outer ray and pink the shell maximum. Light speed is 1.');
    }
    if(mode==='cone'){
      keys=['minR','minT'];factor=1;lo=1-(1-grid.minR)*1.12;hi=1+(1-lo)*.06;
      caption=t('Зелёный — радиальный минимум, фиолетовый — поперечный. В обоих случаях нуль означал бы вырождение.','Green is the radial minimum and violet the transverse one. Zero would mean degeneracy in either case.');
    }
    const g=tauAxes(c,[-.2,.6],[lo,hi],span(-.2,.6,4),span(lo,hi,4,hi-lo<.08?3:2),'η',54);
    if(mode!=='wave')hline(g,-.2,.6,1);
    keys.forEach((k,i)=>g.paint(rows.map(q=>[q.eta,q[k]*factor]),[green,violet,pink][i],i===2?1.6:2.3,i===2?[4,3]:[]));
    g.marker(r.eta);keys.forEach((k,i)=>g.dot(r.eta,r[k]*factor,[green,violet,pink][i],3.5));
    put('ray41Out',fmt(r.eta,4));
    report(id,fmt(r.chi*1000,5),[fmt(r.chi29*1000,5),fmt(r.fast,5),fmt(r.back,5)],
      caption+t(' Максимум за весь путь на полной сетке времени равен ',' Peak over the full time grid is ')+fmt(grid.fast,5)+'.');
  }
  function wide(){
    const id='domain41',c=id+'Plot',mode=val('focus41'),late=mode==='late',region=mode==='region',list=d['pulse-domain'];
    const slider=el('wide41');slider.min=late?758:0;
    const rows=list.slice(+slider.min),r=list[+slider.value],a=rows[0].eta,b=rows.at(-1).eta;
    const g=tauAxes(c,[a,b],region?[.22,1.25]:late?[-.4,.45]:[-.4,1.3],
      late?span(a,b,small(c)?2:4,5):ticks([-.2,-.1,0,.1,.2],1),region?ticks([.3,.6,.9,1.2],1):late?ticks([-.4,-.2,0,.2,.4],1):ticks([-.3,0,.4,.8,1.2],1),'η',43);
    if(region){
      g.paint(rows.map(q=>[q.eta,q.left]).concat(rows.slice().reverse().map(q=>[q.eta,q.right])),'#bd9cff30',0);
      for(const k of ['left','right','xi'])g.paint(rows.map(q=>[q.eta,q[k]]),k==='xi'?green:violet,2);
    }else{
      hline(g,a,b,0);
      const j=rows.findIndex(q=>q.cs2<0);
      g.paint(rows.slice(0,j+1).map(q=>[q.eta,q.cs2]),green,2.3);
      g.paint(rows.slice(j).map(q=>[q.eta,q.cs2]),pink,2.3);
    }
    g.marker(r.eta);g.dot(r.eta,region?r.xi:r.cs2,region||r.cs2>0?green:pink);
    put('wide41Out',fmt(r.eta,6));
    report(id,fmt(r.cs2,5),[fmt(r.R,5),fmt(r.H,5),fmt(r.chi*1e4,5)],region?
      t('Координата ξ луча показана зелёным. Фиолетовые границы отделяют участок, защищённый от краёв оболочки до смены типа.','Green gives the ray coordinate ξ. Violet bounds the region shielded from the shell edges up to the change of type.'):
      t('Показано отношение N/D для часов. Расчёт относится к широкой оболочке. Перенос результата на узкий импульс не обоснован.','Clock coefficient N/D in the broad shell. The conclusion cannot be transferred to the narrow pulse.'));
  }

  function speed(){
    const id='speed41',c=id+'Plot',b=settings[+val('bSpeed41')],rows=d['readout-speed'].filter(q=>q.pico===b);
    const i=+val('sSpeed41'),r=rows[i],ratio=val('vSpeed41')==='ratio';
    const expansion=val('vSpeed41')==='expansion';
    const rate=q=>q.HR+q.speed*Math.cos(q.xi);
    const top=expansion?Math.max(...rows.map(q=>q.HR))*1.08:ratio?Math.max(1,...rows.map(q=>100*(q.time-1)))*1.08:Math.max(1.2,...rows.map(q=>Math.abs(q.speed)))*1.08;
    const bottom=ratio?Math.min(-1,...rows.map(q=>100*(q.clock-1)))*1.08:0;
    const g=tauAxes(c,[0,40],[bottom,top],(small(c)?[0,20,40]:[0,10,20,30,40]).map(j=>[j,fmt(rows[j].s,3)]),span(bottom,top,4,top<3?2:1),'s',51);
    const signed=(n,dp=2)=>(n>1e-12?'+':'')+pc(Math.abs(n)<1e-12?0:n,dp);
    if(!expansion)hline(g,0,40,ratio?0:1);
    const show=(fn,col)=>{g.paint(rows.map((q,j)=>[j,fn(q)]),col,2);g.dot(i,fn(r),col);};
    if(expansion){
      show(q=>q.HR,green);show(rate,violet);
    }else if(ratio){
      show(q=>100*(q.scale-1),green);show(q=>100*(q.clock-1),pink);show(q=>100*(q.time-1),violet);
    }else show(q=>Math.abs(q.speed),pink);
    g.marker(i);
    put('bSpeed41Out',b);put('sSpeed41Out',fmt(r.s,5));
    put(id+'Label',expansion?t('Разница темпов роста','Relative rate change'):t('Смещение точек |v|','Locus speed |v|'));
    put(id+'Caption',expansion?
      t('Зелёная линия — рост радиуса сопутствующей сферы. Фиолетовая — рост радиуса выбранного места замера. Оба темпа даны в единицах c. Время растёт вправо.',
        'Green gives the rate of change of a comoving sphere’s radius. Violet tracks the prescribed measurement radius. Both rates are in units of c. Time increases to the right.'):
      ratio?t('Время растёт вправо. Зелёным показан масштаб, розовым — ход часов, фиолетовым — прошедшее время.',
        'Time increases to the right. Green shows scale, pink clock rate and violet elapsed time.'):
        t('Скорость смены мест измерения в долях c. Пунктир показывает скорость света. Время растёт вправо.',
        'Speed of the measurement locus in units of c. The dashed line marks light speed. Time increases to the right.'));
    const labels=expansion?['HR',t('Место замера','Locus'),t('Разница','Difference')]:
      [t('Ход часов','Clock rate'),t('Время замера','Elapsed time'),t('Масштаб','Scale')];
    labels.forEach((label,j)=>{el(id+'N'+j).previousElementSibling.textContent=label;});
    const vfmt=x=>fmt(Math.abs(x)<1e-10?0:x,2)+' c';
    report(id,expansion?signed(rate(r)/r.HR-1):vfmt(Math.abs(r.speed)),
      expansion?[r.HR,rate(r),rate(r)-r.HR].map(vfmt):[signed(r.clock-1),signed(r.time-1),signed(r.scale-1)],
      t('Темп расширения H = ','Expansion rate H = ')+fmt(r.H,8)+' c/L, ΔH/H₀ = '+signed(r.deltaH,7)+'. '+
      (expansion?
        t('Ход часов относительно фона ','Clock rate relative to the reference ')+signed(r.clock-1)+t('. Разница отражает главным образом ход часов. ','. The difference mainly reflects clock rate. '):
        t('L — минимальный масштаб. Рост площадного радиуса HR = ','L is the minimum scale. Areal expansion HR = ')+fmt(r.HR,2)+' c. ')+
      t('Значения для точек вне защищённой области относятся к однородной модели.','Values outside the protected region refer to the homogeneous model.'));
  }
  listen(speed,'bSpeed41','sSpeed41','vSpeed41');
  listen(front,'offset41','read41','ruler41');
  listen(beam,'signal41','ray41','mode41');
  listen(wide,'focus41','wide41');
})();
