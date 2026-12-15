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

  const d=window.sixData,sources=d['dust-radii-source'];
  const lag=(id,mode)=>d['dust-radii'].find(q=>q.id===id&&q.mode===mode);
  const plot=(g,rows,x,y,col)=>{g.paint(rows.map(q=>[x(q),y(q)]),col,2);rows.forEach(q=>g.dot(x(q),y(q),col,3.4));};
  function energy(){
    const id='scale41',c=id+'Plot',origin=val('source41'),r=sources.find(q=>q.origin===origin);
    const m=d['dust-fraction'].find(q=>q.origin===origin&&q.mode===val('lagScale41')&&q.margin===.05);
    const g=tauAxes(c,[.5,4.5],[0,1.53],(small(c)?['M','S','S*','R']:['Mandal','Shen','Shen*','Rakshit']).map((q,i)=>[i+1,q]),span(0,1.5,5),'',40);
    sources.forEach((q,i)=>{
      const x=i+1,y=q.x2,col=q===r?(y>1?pink:green):violet;
      g.paint([[x-.25,0],[x-.25,y],[x+.25,y],[x+.25,0]],col+(q===r?'b0':'44'),0);
      g.paint([[x-.25,y],[x+.25,y]],col,2);
    });
    hline(g,.5,4.5,1);
    report(id,fmt(r.x2,3),[fmt(r.logL,3),fmt(r.relative,3)+' ×',pc(m.bg,2)],
      r.x2>1?t('При этих условиях другие источники должны давать не менее ','Under these assumptions other sources must supply at least ')+pc(1-1/r.x2)+t(' потока W2.',' of W2.') :
      t('Энергетический предел выполнен. Одновременное объяснение задержек предъявляет дополнительные требования.','The energy bound is satisfied. Reproducing the lags introduces additional constraints.'));
  }
  function map(){
    const id='map41',c=id+'Plot',origin=val('light41'),mode=val('lagMap41'),mix=+val('grains41');
    const enabled=origin==='Rakshit'&&mix===1;
    el('angle41').disabled=!enabled;
    if(!enabled)el('angle41').value='0';
    const angle=+val('angle41'),width=Math.cos(angle*Math.PI/180),start=(1-width)/2;
    const test=q=>q.origin===origin&&q.mode===mode&&q.mix===mix&&(angle?q.angle===angle:q.n===128);
    const a=d[angle?'dust-radii-open':'dust-radii-map'].find(test),p=d[angle?'dust-radii-sectors':'dust-radii-patches'].filter(test),l=lag(1716222,mode);
    const g=tauAxes(c,[0,1],[350,1860],span(0,1,4,2),ticks([400,800,1200,1600,1800]),'u',48);
    if(angle){
      g.marker(start);g.marker(1-start);
    }
    if(!p.length){
      const node=el(c),ctx=node.getContext('2d');
      ctx.textAlign='center';ctx.fillStyle=pink;
      ctx.fillText(t('Нет решения на сетке','No grid solution'),node.clientWidth/2,node.clientHeight/2);
      report(id,'—',[pc(a.lower,2),'—',l.t1+' / '+l.t2],t('Получен только нулевой отклик. У него нет средней задержки.','Only a zero response was found. Its mean lag is undefined.'));
      return;
    }
    p.forEach(q=>g.dot(start+width*(q.i+.5)/q.n,q.T,[green,violet,pink][q.beta],3.4*Math.sqrt(q.share)));
    report(id,pc(a.bg,2),[pc(a.lower,2),pc(a.cover,1),l.t1+' / '+l.t2],angle?
      t('Пунктир ограничивает доступные направления. Заданный угол служит проверкой чувствительности и не измерен у J0209.','Dashed lines bound the available directions. The chosen angle is a sensitivity test and has not been measured for J0209.'):a.bg>0?
      t('Границы получены из потока и времени отклика в обеих полосах. Покрытие почти всего неба требует отдельной проверки самопоглощения.','Bounds use both fluxes and mean response times. Near-total coverage calls for a separate self-absorption check.'):
      t('Найден пример без постоянного фона. Это согласование четырёх чисел. Форма кривых блеска остаётся непроверенной.','One example needs no constant background. It matches four numbers. The light-curve shapes remain untested.'));
  }
  function radius(){
    const id='radius41',c=id+'Plot',obj=+val('objR41'),mode=val('lagR41'),s=val('scenario41');
    const test=q=>q.id===obj&&q.mode===mode;
    const a=lag(obj,mode),fit=d['dust-radii-fit'].find(q=>test(q)&&q.scenario===s);
    const r=fit.found?fit:d['dust-radii-timing'].find(test);
    const dt=(temp,k)=>r['d'+temp]+k*r['r'+temp]*(1+a.z)*r['c'+temp];
    const bounds=[dt('h',-1),dt('h',1),dt('c',-1),dt('c',1)];
    const [hl,hr,cl,cr]=bounds,top=Math.ceil(Math.max(hr,cr)/100)*100;
    const xs=[0,...bounds,top].sort((x,y)=>x-y);
    const g=tauAxes(c,[0,top],[0,1.04],span(0,top,small(c)?2:4,0),span(0,1,4,2),t('сут','d'),43);
    const frac=(x,a,b)=>Math.max(0,Math.min(1,(x-a)/(b-a)));
    for(const [w,k,col] of [[r.w1,a.t1,green],[r.w2,a.t2,violet]]){
      g.paint(xs.map(x=>[x,(1-w)*frac(x,hl,hr)+w*frac(x,cl,cr)]),col,2.2);
      g.paint([[k,0],[k,1]],col,1,[3,4]);
    }
    report(id,fmt(a.ratio,2)+' ×',[a.t1,a.t2,r.th+' / '+r.tc],
       (fit.found?t('Воспроизведены две задержки и два медианных потока. ','Two mean lags and both median fluxes are matched. '):
       t('На этой сетке совпадения по потокам нет. Показан пример только для задержек при табличной L. ','No flux match on this grid. The figure uses a timing-only example at the tabulated luminosity. '))+
       t('Доля холодного пояса в отклике W1 и W2 равна ','Cool belt share of W1 and W2 response is ')+pc(r.w1,2)+t(' и ',' and ')+pc(r.w2,2)+'.');
  }
  const prob=p=>p<.0001?p.toExponential(2).replace('.',t(',','.')):fmt(p,5);
  function flux(){
    const id='flux41',c=id+'Plot',obj=+val('objF41'),mode=val('fluxMode41');
    const r=d['echo-six'].find(q=>q.id===obj&&q.mode===mode);
    const pairs=d['echo-six-flux'].filter(q=>q.id===obj&&q.visit);
    const type=mode==='raw'||mode==='raw_adcerr'?'raw':'adc';
    const err=q=>mode==='raw'||mode==='adc_rawerr'?q.raw_err:mode==='max'||mode==='guard'?Math.max(q.raw_err,q.adc_err):q.adc_err;
    const pts=pairs.filter(q=>q.band==='W1').map(a=>{
      const b=pairs.find(q=>q.band==='W2'&&a.visit===q.visit);
      return [a[type],b[type],err(a),err(b),a.visit];
    });
    function extent(k){
      const lo=Math.min(...pts.map(p=>p[k]-p[k+2])),hi=Math.max(...pts.map(p=>p[k]+p[k+2]));
      return [lo-.08*(hi-lo),hi+.08*(hi-lo)];
    }
    const [l,h]=extent(0),[b,u]=extent(1);
    const g=tauAxes(c,[l,h],[b,u],span(l,h,small(c)?2:4,h-l<.3?3:2),span(b,u,4,u-b<.3?3:2),'W1',54);
    const f=x=>r.offset+r.slope*x;
    const x0=Math.max(l,(b-r.offset)/r.slope),x1=Math.min(h,(u-r.offset)/r.slope);
    if(x0<x1)g.paint([[x0,f(x0)],[x1,f(x1)]],violet,2);
    for(const [x,y,dx,dy,v] of pts){
      const col=v===r.skip?pink:green;
      g.paint([[x-dx,y],[x+dx,y]],col+'aa',1.1);g.paint([[x,y-dy],[x,y+dy]],col+'aa',1.1);g.dot(x,y,col,3.4);
    }
    const ar=d['echo-correlation'].find(q=>q.id===obj&&q.mode===mode&&q.ar_lo);
    report(id,fmt(r.q,2),[r.n,prob(r.p),prob(r.p_all)],
      t('Без пары № ','Excluding pair ')+r.skip+t(' локальное p равно ',' gives local p = ')+prob(r.loo)+'. '+
      t('Максимальная разница дат в паре — ','Largest within-pair time offset is ')+fmt(r.lag_max,2)+days+'.'+(ar?t(' Отклонение сохраняется при любой корреляции AR(1) внутри каждой полосы при независимых полосах.',' Rejection survives any AR(1) correlation within each band if the bands are independent.') : ''));
  }
  function power(){
    const id='power41',c=id+'Plot',obj=+val('objP41'),i=+val('delay41');
    const g=tauAxes(c,[0,900],[0,104],ticks(small(c)?[0,300,600,900]:[0,180,365,540,730,900]),ticks([0,25,50,75,100]),t('сут','d'));
    const rows=m=>d['echo-six-power'].filter(q=>q.id===obj&&q.mode===m);
    const a=rows('raw')[i],b=rows('adc')[i];g.marker(b.delay);
    for(const [k,col] of [['raw',green],['adc',violet]]){
      plot(g,rows(k),r=>r.delay,r=>100*r.detect,col);
      g.dot(b.delay,100*rows(k)[i].detect,col,5);
    }
    put('delay41Out',b.delay+days);
    report(id,pc(b.detect),[pc(a.detect),pc(b.detect),b.draws],
      t('Порог p < 0,05 / 15 052. Отклонение модели постоянного цвета ещё не доказывает конкретную задержку.','Threshold p < 0.05 / 15,052. Rejecting fixed colour does not establish a specific lag.'));
  }

  let prevMode='';
  function sed(){
    const id='sed41',c=id+'Plot',mode=val('sedMode41'),slider=el('sedIndex41'),tol=el('sedErr41');
    const star=mode==='star',ap=mode==='aperture';
    const rows=star?d['j0209-stars'].filter(q=>q.k===+tol.value):ap?d['j0209-apertures']:d.j0209;
    tol.hidden=tol.previousElementSibling.hidden=!star;
    slider.max=rows.length-1;
    if(mode!==prevMode){slider.value=star?20:ap?1:10;prevMode=mode;}
    const r=rows[+slider.value];
    const labels=star?[t('Необходимо','Required'),t('Вклад звёзд','Star limit'),t('Недостача','Shortfall')]:
      ap?['IRAC1','IRAC2',t('К пределу','To limit')]:[t('Полоса','Band'),t('Длина волны','Wavelength'),t('Ошибка, мЯн','Error, mJy')];
    el(id).querySelectorAll('dt').forEach((k,i)=>k.textContent=labels[i]);
    if(star){
      const g=tauAxes(c,[2000,4500],[0,.54],ticks(small(c)?[2000,3250,4500]:[2000,2500,3000,3500,4000,4500]),span(0,.5,5),'K',44);
      g.paint(rows.map(q=>[q.Tmin,q.upper]),green,2.4);
      hline(g,2000,4500,r.need,pink);g.marker(r.Tmin);g.dot(r.Tmin,r.upper,green);
      put('sedIndex41Out',r.Tmin+' K');
      report(id,fmt(r.upper,4),[fmt(r.need,4),fmt(r.upper,4),fmt(Math.max(0,r.need-r.upper),4)],
        t('Зелёный — максимум для прозрачной смеси чёрных тел с заданной минимальной температурой по полосе K. Розовый — необходимая примесь в IRAC2.','Green is the K-band upper limit for unobscured blackbodies above the selected temperature floor. Pink is the required extra flux in IRAC2.'));
    }else if(ap){
      const g=tauAxes(c,[1,7],[.5,1],rows.map((q,j)=>[j+1,q.aperture==='AUTO'?'A':q.aperture]),span(.5,1,5),'№',45);
      for(const [k,col] of [['f1',violet],['f2',green]])rows.forEach((q,j)=>g.dot(j+1,q[k],col,q===r?6:3));
      g.marker(+slider.value+1);put('sedIndex41Out',r.radius?fmt(r.radius,2)+'″':'AUTO');
      report(id,fmt(r.f2,4),[fmt(r.f1,4),fmt(r.f2,4),fmt(r.x2,3)+' ×'],
        t('Апертура 1–6 и автоматическая оценка A. Фиолетовый — IRAC1, зелёный — IRAC2. Это разные измерения одного изображения.','Apertures 1–6 and automatic photometry A. Violet is IRAC1 and green is IRAC2. These measurements share the same image.'));
    }else{
      const g=tauAxes(c,[.32,4.72],[-2,.08],ticks([.5,1,2,3,4],1),[.01,.03,.1,.3,1].map(x=>[Math.log10(x),fmt(x,2)]),t('мкм','μm'),49);
      for(const q of rows){
        const col={PS1:violet,UKIDSS:pink,SpIES:green}[q.survey];
        g.paint([[q.wave,Math.log10(q.flux-q.err)],[q.wave,Math.log10(q.flux+q.err)]],col,1.5);
        g.dot(q.wave,Math.log10(q.flux),col,q===r?6:3.5);
      }
      g.marker(r.wave);put('sedIndex41Out',r.survey+' · '+r.band);
      report(id,fmt(r.flux,5),[r.band,fmt(r.wave,3)+t(' мкм',' μm'),fmt(r.err,5)],
        t('Логарифмическая шкала потока. Фиолетовый — PS1, розовый — UKIDSS, зелёный — Spitzer.','Logarithmic flux scale. Violet shows PS1, pink UKIDSS and green Spitzer.'));
    }
  }
  listen(sed,'sedMode41','sedIndex41','sedErr41');
  listen(energy,'source41','lagScale41');
  listen(map,'light41','lagMap41','grains41','angle41');
  listen(radius,'objR41','lagR41','scenario41');
  listen(flux,'objF41','fluxMode41');
  listen(power,'objP41','delay41');
})();
