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

  const data=window.responseData;
  const mean=xs=>xs.reduce((a,b)=>a+b,0)/xs.length;
  const pv=p=>p<.0001?p.toExponential(1).replace('.',t(',','.')).replace('e-', 'e−'):fmt(p,4);
  const daysAxis=(c,range,ys,yTicks)=>{
    const [a,b]=range;
    return tauAxes(c,[a,b],ys,span(a,b,small(c)?2:4,0),yTicks,'',48);
  };
  const line=(g,arr,key,color,width=2)=>g.paint(arr.map(r=>[r.mjd,r[key]]),color,width);
  function forecastPlot(c,rows,late){
    const low=Math.min(...rows.map(r=>Math.min(r.pred-r.sd,r.flux-r.err)));
    const high=Math.max(...rows.map(r=>Math.max(r.pred+r.sd,r.flux+r.err)));
    const a=Math.floor(low*20-0.5)/20,b=Math.ceil(high*20+.5)/20;
    const yt=span(a,b,4,3);
    const g=daysAxis(c,late?[59000,60600]:[55000,59000],[a,b],yt);
    g.paint([...rows.map(r=>[r.mjd,r.pred+r.sd]),...rows.slice().reverse().map(r=>[r.mjd,r.pred-r.sd])],'#173831',0);
    line(g,rows,'pred',green);
    for(const r of rows){
      g.paint([[r.mjd,r.flux-r.err],[r.mjd,r.flux+r.err]],white);
      g.dot(r.mjd,r.flux,white,3.3);
    }
  }
  function forecast(){
    const id='late42',b=+val('bandL42'),key=val('modelL42'),floor=+val('floor42')/100;
    const sel=q=>q.origin===(key==='mandal'?'Mandal':'Rakshit')&&q.mix===1&&q.angle===({main:10,wide:30,iccf:10,mandal:0})[key]&&
      q.mode===(key==='main'||key==='wide'?'jav':'adc')&&q.floor===floor;
    const m=data['dust-radii-future'].find(sel);
    const rows=data['dust-radii-future-flux'].filter(sel),one=rows.filter(r=>r.band===b);
    forecastPlot(id+'Plot',one,true);
    const above=rows.filter(r=>r.flux>r.pred).length;
    const check=m.p<.05?t('Расхождение пересекает порог 5 %.','The discrepancy crosses the 5% threshold.'):t('Расхождение не достигает порога 5 %.','The discrepancy stays below the 5% threshold.');
    report(id,pv(m.p),[fmt(mean(one.map(r=>r.flux)),3),fmt(mean(one.map(r=>r.pred)),3),fmt(m.q)],
      t('Выше прогноза '+above+' из 18 значений. ',above+' of 18 values exceed prediction. ')+check+
      t(' Порог относится только к выбранной карте, закону переменности и ошибкам.',' This test applies only to this map, variability law and error model.'));
  }
  function comparison(){
    const id='control42',c=id+'Plot',rows=data['j0209-control'].filter(r=>r.case===val('mask42')&&r.band==='W'+val('bandC42'));
    const late=rows.filter(r=>r.late),ratios=late.map(r=>r.ratio).sort((a,b)=>a-b);
    const a=Math.floor(10*Math.min(...rows.map(r=>r.lo)))/10,b=Math.ceil(10*Math.max(...rows.map(r=>r.hi)))/10;
    const g=tauAxes(c,[.5,22.5],[a,b],ticks([1,5,9,13,18,22]),span(a,b,4,2),'',43);
    hline(g,.5,22.5,1);g.marker(13.5);
    rows.forEach(r=>{
      const col=r.late?pink:green;
      g.paint([[r.epoch,r.lo],[r.epoch,r.hi]],col);
      g.dot(r.epoch,r.ratio,col,3.5);
    });
    const n=rows.map(r=>r.nstar),lo=Math.min(...n),hi=Math.max(...n);
    report(id,'+'+pc(ratios[4]-1),[fmt(ratios[0],3),ratios.filter(q=>q>1).length+' / 9',lo===hi?lo:lo+'–'+hi],
      t('Сравнения с соседями используют общие измерения J0209. Нельзя считать их независимыми повторениями опыта.',
      'Comparisons with different neighbours share measurements of J0209. They are statistically dependent.'));
  }
  function heating(){
    const id='ztf42',c=id+'Plot',rows=data['dust-radii-dependence'].filter(q=>q.gain===+val('gain42')),r=rows[+val('corr42')];
    put('corr42Out',fmt(r.r));
    const g=tauAxes(c,[0,1],[0,90],span(0,1,5),span(0,90,3,0),'r');
    hline(g,0,1,28.86929943);
    g.paint(rows.map(q=>[q.r,q.q]),violet,2);g.marker(r.r);g.dot(r.r,r.q,white,4.5);
    report(id,pv(r.p),[fmt(r.q),pc(1-r.r*r),pv(rows[100].p)],
      t('Сам оптический ряд плохо согласуется с принятой моделью (p = 0,029). Выбор корреляции после проверки не даёт независимого подтверждения.',
      'The optical model itself fits poorly (p = 0.029). Choosing a correlation after testing gives no independent confirmation.'));
  }
  function optical(){
    const id='optical42',c=id+'Plot',key=val('gap42');
    const sel=q=>q.id===+val('target42')&&q.band==='W'+val('bandO42');
    const rows=data['echo-optical-profile'].filter(sel);
    const r=data['echo-optical-iccf'].find(q=>sel(q)&&q.case===key&&q.mode==='adc');
    const a=rows[0].lag,b=rows[rows.length-1].lag;
    const xt=ticks([a,0,...(small(c)?[]:[Math.round(b/2)]),b]);
    const g=tauAxes(c,[a-10,b+10],[-1,1],xt,span(-1,1,4),'',44);
    const trace=(k,col)=>{
      let s=[];
      for(const v of rows){
        if(v[k]===null){if(s.length)g.paint(s,col,1.7);s=[];}
        else s.push([v.lag,v[k]]);
      }
      if(s.length)g.paint(s,col,1.7);
    };
    trace('base',green);if(key!=='base')trace(key,pink);
    g.marker(r.lag);
    if(r.r!==null)g.dot(r.peak,r.r,white,4);
    report(id,r.cent===null?'—':fmt(r.cent,1)+days,[r.lag+days,r.peak===null?'—':r.peak+days,r.r===null?'—':fmt(r.r,3)],
      t('На опубликованной задержке опорных дат в двух направлениях ','Support counts in both directions at the published lag are ')+r.nir+t(' и ',' and ')+r.nopt+'. '+
      (r.at===null?t('Для двусторонней оценки их недостаточно.','Insufficient for a two-way estimate.'):t('Корреляция на этом сдвиге ','Correlation at that lag is ')+fmt(r.at,3)+'.'));
  }
  function initial(){
    const id='early42',b=+val('bandE42');
    const sel=r=>r.origin==='Rakshit'&&r.mode==='jav'&&r.angle===10&&r.mix===1&&r.law===val('law42');
    const m=data['dust-radii-predict'].find(sel);
    const rows=data['dust-radii-curves'].filter(q=>sel(q)&&q.band===b).map(q=>({mjd:q.day,flux:q.observed,err:q.error,pred:q.pred,sd:q.sigma}));
    forecastPlot(id+'Plot',rows,false);
    report(id,pv(m.tail),[fmt(m.q),fmt(m.vsind),fmt(m['gain'+b],3)],
      t('Карта Rakshit · JAVELIN · 10°. Отрицательное Δ ln L означает, что модель с той же ИК-ковариацией без связи с оптикой лучше описывает данные.',
      'Rakshit · JAVELIN · 10°. A negative Δ ln L favours a model with the same infrared covariance independent of optical light.'));
  }
  function amplitude(){
    const id='amplitude42',c=id+'Plot',code=+val('case42');
    const r=data['echo-amplitude-thermal'].find(v=>v.case===code);
    const rows=data['echo-amplitude-flux'].filter(v=>v.case===code&&v.band==='W'+val('bandA42'));
    const m=data['echo-amplitude-optical'].find(v=>v.k===r.k&&v.group==='g');
    const g=daysAxis(c,[55000,59000],[-2.2,2.2],ticks([-2,-1,0,1,2]));
    for(const s of [-1,1])hline(g,55000,59000,s*r.k,violet);
    for(const q of rows){
      g.paint([[q.mjd,0],[q.mjd,q.residual]],green,1.5);
      g.dot(q.mjd,q.residual,green,3.5);
    }
    report(id,r.changes,[fmt(r.tmax,0)+' K',pc(r.amplitude),m.missed+' / '+m.n],
      t('Уровни L/L₀ равны ','The two L/L₀ levels are ')+fmt(r.low,3)+t(' и ',' and ')+fmt(r.high,3)+
      t('. Подгонка воспроизводит ИК-потоки без проверки физического механизма переключений.','. The fit reproduces infrared fluxes without establishing a physical switching mechanism.'));
  }
  listen(forecast,'bandL42','modelL42','floor42');
  listen(comparison,'bandC42','mask42');
  listen(heating,'corr42','gain42');
  listen(optical,'target42','bandO42','gap42');
  listen(initial,'bandE42','law42');
  listen(amplitude,'bandA42','case42');
})();
