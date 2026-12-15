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

  const line=(g,rows,x,y,col,w=2)=>g.paint(rows.map(r=>[x(r),y(r)]),col,w);
  const band=(g,rows,x,lo,hi,col)=>{
    const bottom=rows.map(r=>[x(r),lo(r)]),top=rows.map(r=>[x(r),hi(r)]);
    g.paint([...bottom,...top.slice().reverse()],col+'24',0);
    g.paint(bottom,col,2);g.paint(top,col,1);
  };
  const exp=x=>x.toExponential(2).replace('.',t(',','.')).replace('e+','e').replace('e-','e−');
  const pretty=x=>x>=1000||x<.001?exp(x):fmt(x,3);

  const d=window.meterData;
  function rates(){
    const id='speed44',rows=d['sensor-motion'].filter(q=>q.pico===+val('b44'));
    const i=+val('clock44'),r=rows[i],x=u=>1-u.s;
    const site=u=>u.site;
    put('clock44Out',fmt(r.s,5));
    const times=[0,20,40].map(j=>[x(rows[j]),fmt(rows[j].s,3)]);
    const g=tauAxes(id+'Plot',[-1/32,1/32],[25,115],times,ticks([30,50,70,90,110]),'s');
    line(g,rows,x,u=>u.HR,green);line(g,rows,x,site,pink);
    g.marker(x(r));g.dot(x(r),site(r),pink);g.dot(x(r),r.HR,green);
    report(id,pc(site(r)/r.HR-1,2),[fmt(r.HR)+' c',fmt(site(r))+' c',fmt(r.speed)+' c'],
      t('Темп расширения H изменился относительно фона всего на +','The expansion rate H differs from the reference by only +')+
      pc(r.deltaH,8)+t('. Основное расхождение даёт ход часов. Местный сдвиг относится к точкам замера. Информация движется не быстрее света.',
      '. Most of the mismatch comes from clock rates. Local drift describes measurement sites. Information travels at most at light speed.'));
  }
  function flight(){
    const id='flight44',rows=d['sensor-motion'].filter(q=>q.pico===+val('b44'));
    const r=rows[+val('clock44')],x=u=>1-u.s,v=+val('launch44')/10000;
    const speed=u=>v*u.z/Math.hypot(Math.sqrt(1-v*v)*u.zi,v*u.z);
    const start=fmt(v,4)+' c',now=speed(r);
    put('launch44Out',start);put('time44Out',fmt(r.s,5));
    const times=[0,20,40].map(j=>[x(rows[j]),fmt(rows[j].s,3)]);
    const top=v>0?v*1.05:.06;
    const g=tauAxes(id+'Plot',[-1/32,1/32],[-top*.05,top],times,span(0,v||.06,4,v&&v<.005?5:4),'s',65);
    hline(g,-1/32,1/32,v);line(g,rows,x,speed,green);g.marker(x(r));g.dot(x(r),now,green);
    report(id,fmt(now*299792.458,0)+t(' км/с',' km/s'),[start,fmt(now,5)+' c',v?pc(now/v-1,2):'—'],
      t('При 10¹² b = ','At 10¹² b = ')+r.pico+t(' сигнал по световому фронту движется локально со скоростью c. Числа для датчика получены на фоне A = 0. При ненулевой записи траектория возмущается.',
      ' the light front travels locally at c. Sensor speeds use the A = 0 background. A nonzero record perturbs the trajectory.'));
  }
  function path(){
    const id='initial44',rows=d['comoving-bound'],r=rows[+val('pos44')-96];
    put('pos44Out',fmt(r.x,5));
    const g=tauAxes(id+'Plot',[.375,.91],[0,95],ticks([.4,.55,.7,.85],2),ticks([0,20,40,60,80]),'X');
    line(g,rows,u=>u.x,u=>u.base/1000,violet);
    line(g,rows,u=>u.x,u=>(u.base-2500)/1000,green);
    g.marker(r.x);g.dot(r.x,(r.base-2500)/1000,green);
    report(id,r.base-2500,[r.base,5593,'162–280'],
      t('Проверен внутренний путь волны при симметричной настройке. Оценка не охватывает динамику всей внешней области, несферические возмущения и шум прибора.',
      'The estimate covers the interior wave path under symmetric settings. It excludes the full exterior evolution, aspherical disturbances and meter noise.'));
  }
  function cost(){
    const id='cost44',rows=d['meter-cost'].filter(u=>u.target===+val('prob44'));
    const r=rows[+val('signal44')+80],x=u=>Math.log10(u.t);
    put('signal44Out',fmt(r.t,3));
    const xt=[-2,-1,0,1,2].map(n=>[n,fmt(10**n,Math.max(0,-n))]);
    const g=tauAxes(id+'Plot',[-2,2],[-5,5.25],xt,[[-4,'10⁻⁴'],[-2,'10⁻²'],[0,'1'],[2,'10²'],[4,'10⁴']],'t',48);
    for(const [key,col] of [['total',green],['kick',pink],['gauss_lower',violet]]){
      line(g,rows,x,u=>Math.log10(u[key]),col);g.dot(x(r),Math.log10(r[key]),col,3);
    }
    g.marker(x(r));
    report(id,pretty(r.total),[pretty(r.signal),pretty(r.preparation),pretty(r.kick)],
      (r.no_squeeze===null?t('Без сжатия цель недостижима. Предел точности ','Without squeezing the target is out of reach. Accuracy ceiling ')+pc(r.ceiling,2):
      t('Без сжатия вклад измерения не меньше ','Without squeezing the measurement contributes at least ')+pretty(r.no_squeeze))+
      t('. При свободном выборе сигнала минимум энергии ','. With adjustable signal strength minimum energy is ')+pretty(r.min_total)+t(' при t = ',' at t = ')+fmt(r.opt_t,3)+'.');
  }
  function pulse(){
    const id='pulse44',rows=d['meter-pulse'],r=rows[+val('duration44')],x=u=>u.phase/(2*Math.PI);
    put('duration44Out',fmt(x(r),4));
    const g=tauAxes(id+'Plot',[0,2],[48,100],span(0,2,4),ticks([50,60,70,80,90,100]),'T');
    line(g,rows,x,u=>100*u.raw,violet);line(g,rows,x,u=>100*u.fixed,green);
    g.marker(x(r));g.dot(x(r),100*r.fixed,white);
    report(id,pc(r.fixed,2),[fmt(r.gain,3),r.cost_box===null?'∞':pretty(r.cost_box),pretty(r.cost_switch)],
      (r.gain===0?t('Вся информация в показании потеряна. ','This reading has lost all information. '):'')+
      t('Без коррекции сдвига точность ','Without shear compensation accuracy is ')+pc(r.raw,2)+
      t('. Цена переключения предполагает свободный выбор фазы. Энергия управления не учтена.',
      '. The switched cost assumes a freely chosen phase. Control energy is omitted.'));
  }
  function reach(){
    const id='reach44',rows=d['lineage-cone-window'],r=rows.find(u=>Math.abs(100*u.ht- +val('wait44'))<1e-9);
    put('wait44Out',fmt(r.ht));
    const g=tauAxes(id+'Plot',[0,2],[0,.95],span(0,2,4),span(0,.8,4),'HΔτ',40);
    hline(g,0,2,3/8);line(g,rows,u=>u.ht,u=>u.aperture,violet);line(g,rows,u=>u.ht,u=>u.reach,green);
    g.marker(r.ht);g.dot(r.ht,r.reach,green);g.dot(r.ht,r.aperture,violet,3);
    report(id,r.hit?'2 / 2':'0 / 2',[fmt(r.aperture,4),fmt(r.reach,4),fmt(Math.log(1.6),6)],
      r.hit?t('Свет с обеих сторон уже мог встретиться в центре.','Light from both sides could have met at the centre.'):
      r.inside?t('Свет достиг противоположных краёв. В одной точке сигналов ещё нет.','Light reached opposite edges. The signals cannot yet meet.') :
      t('Свет ещё не достиг станции. Минимальный срок до края равен ln(31/20) в единицах 1/H.',
      'Light has yet to reach the station. The earliest edge arrival is ln(31/20) in units of 1/H.'));
  }
  function cone(){
    const id='cone44',[p,e]=[[.8,.1],[1,.1],[.8,.2],[1,0]][+val('chance44')];
    const rows=d['lineage-cone'].filter(u=>u.p===p&&u.e===e&&u.m===+val('copies44')),r=rows[+val('level44')-1];
    put('level44Out',r.n);
    const g=tauAxes(id+'Plot',[1,128],[48,102],ticks([1,32,64,96,128]),ticks([50,60,70,80,90,100]),'n');
    band(g,rows,u=>u.n,u=>100*u.all_lo,u=>100*u.all_hi,green);
    band(g,rows,u=>u.n,u=>100*u.local_lo,u=>100*u.local_hi,pink);
    g.marker(r.n);g.dot(r.n,100*r.local_lo,pink);
    const fmtBound=(v,up,k)=>fmt((up?Math.ceil:Math.floor)(100*v*10**k)/10**k,k);
    const result=r.m===1?pc(r.local_lo,3):fmtBound(r.local_lo,false,2)+'–'+fmtBound(r.local_hi,true,2)+' %';
    report(id,result,[fmtBound(r.all_lo,false,2)+' %',fmtBound(r.all_hi,true,2)+' %',pc(r.survival_local,3)],
      t('Ожидаемое число записей во всей сети — ','Expected records across the network are ')+
      (r.mean_all<1e6?fmt(r.mean_all,0):exp(r.mean_all))+t(', в центре — ', ', local expectation ')+pretty(r.mean_local)+
      (r.m===1?t('. При сколь угодно долгом ожидании доступны не более двух копий.','. At most two copies are accessible even with unlimited waiting.'):
      t('. Здесь допускается рост числа независимых записей по одному адресу.','. This scenario allows growing numbers of independent records per address.')));
  }
  el('clock44').addEventListener('input',()=>{el('time44').value=val('clock44');});
  el('time44').addEventListener('input',()=>{el('clock44').value=val('time44');});
  listen(rates,'b44','clock44','time44');listen(flight,'launch44','b44','clock44','time44');listen(path,'pos44');listen(cost,'prob44','signal44');
  listen(pulse,'duration44');listen(reach,'wait44');listen(cone,'level44','copies44','chance44');
})();
