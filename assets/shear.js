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
  const data=window.shearData;
  function run(){
    const tag=+val('case40'),rows=data.shear.filter(q=>q.tag===tag),last=rows.at(-1).eta;
    const end=val('view40')==='end',start=end?(tag<=3?last-.005:last-.06):-.2;
    const series=rows.filter(q=>q.eta>=start-1e-10);
    const r=series[Math.round((series.length-1)*val('time40')/1000)];
    const a=series[0].eta,b=last,lo=Math.min(0,...series.map(p=>Math.min(p.c12,p.c3))),hi=Math.max(1,...series.map(p=>Math.max(p.c12,p.c3)));
    const d=hi-lo;
    const g=tauAxes('run40Plot',[a,b],[lo-.08*d,hi+.08*d],
      span(a,b,small('run40Plot')?2:4,end?(tag<=3?5:3):2),span(lo,hi,4,2),'η',45);
    g.paint([[a,lo-.08*d],[b,lo-.08*d],[b,0],[a,0]],'#ff88bf15',0);
    hline(g,a,b,0);hline(g,a,b,1,'#9a9aa1');
    g.marker(r.eta);
    for(const [key,c] of [['c12',green],['c3',violet]]){
      g.paint(series.map(p=>[p.eta,p[key]]),c,2);
      g.dot(r.eta,r[key],c,4);
    }
    put('time40Out',fmt(r.eta,6));
    const cert=data['shear-bounds'][tag];
    let msg=t('Численный опыт без интервального доказательства. ','Numerical run without interval verification. ');
    if(cert){
      msg=cert.left===null?t('Строгая проверка до η = ','Interval verification through η = ')+fmt(last,5)+t('. Оба квадрата скоростей остаются положительными.','. Both squared speeds remain positive.'):
        t('Первый нуль заключён в интервале η от ','The first zero is enclosed between η = ')+fmt(Math.floor(cert.left/cert.left_den*1e8)/1e8,8)+t(' до ',' and ')+fmt(Math.ceil(cert.right/cert.right_den*1e8)/1e8,8)+'.';
    }
    report('run40',fmt(Math.min(r.c12,r.c3),4),[fmt(r.H,5),fmt(r.D,7),fmt(r.c3,4)],msg);
  }
  function gradient(){
    const r=data['shear-gradient'].find(q=>Math.round(q.eta*1000)===+val('epoch40'));
    const t0=+val('fraction40')/100,y=r.N/r.D;
    const g=tauAxes('gradient40Plot',[0,1.25],[-.75,5.3],ticks([0,.25,.5,.75,1,1.25],2),ticks([0,1,2,3,4,5]),'',32);
    hline(g,0,1.25,0);g.marker(t0);
    const transverse=x=>y*(1-x*x);
    for(const [fn,c] of [[x=>y*(x+1)**2,green],[x=>y*(x-1)**2,violet],[transverse,pink]]){
      g.paint(Array.from({length:126},(_,i)=>[i/100,fn(i/100)]),c,1.9);g.dot(t0,fn(t0),c,4);
    }
    put('fraction40Out',fmt(t0,2));put('epoch40Out',fmt(r.eta,3));
    report('gradient40',fmt(transverse(t0),4),[fmt(r.critical*1e6,3),fmt(t0*r.critical*1e6,3),fmt(r.light*1e6,4)],
      t('Для этой семьи первый выход за световой конус происходит при p / p* ≈ ','For this family the first light-cone crossing occurs at p / p* ≈ ')+fmt(r.light/r.critical,5)+'.');
  }
  function state(){
    const rows=data.cutoff,r=rows[+val('shift40')],x=r.dv*1e7;
    const g=tauAxes('state40Plot',[-6,2],[-1.35,1.4],ticks([-6,-4,-2,0,2]),ticks([-1,-.5,0,.5,1],1),'',35);
    hline(g,-6,2,1);hline(g,-6,2,0);
    g.paint(rows.map(p=>[p.dv*1e7,p.cs2]),violet,2);g.marker(x);g.dot(x,r.cs2,green,4);
    put('shift40Out',fmt(x,2));
    report('state40',fmt(r.cs2,4),[fmt(r.D*1e6,4),fmt(r.N*1e6,4),fmt(r.H,7)],
      t('Между −4,0 и −3,5 на этой шкале N обращается в нуль при положительном D.','Between −4.0 and −3.5 on this scale N vanishes while D stays positive.'));
  }
  function contact(){
    const rows=data['cutoff-window'],r=rows[+val('window40')];
    const g=tauAxes('contact40Plot',[.875,1.125],[-.4,10.4],ticks([.9,.95,1,1.05,1.10],2),ticks([0,2,4,6,8,10]),'',31);
    g.paint(rows.map(p=>[p.s,p.W*10]),violet,1.6);g.paint(rows.map(p=>[p.s,p.ML/1e9]),green,2);
    g.marker(r.s);g.dot(r.s,r.ML/1e9,green,4);
    put('window40Out',fmt(r.s,5));
    const peak=fn=>fmt(Math.max(...rows.filter(fn).map(q=>q.ML))/1e9,3);
    report('contact40',fmt(r.ML/1e9,3),[fmt(r.W,4),peak(p=>p.s>1),peak(p=>p.s<1)],
      t('Пики даны по сетке в миллиардах. Ограничение сохраняется при сколь угодно слабой записи.','Peaks are grid estimates in billions. The bound persists as the record amplitude tends to zero.'));
  }
  listen(run,'case40','view40','time40');
  listen(gradient,'epoch40','fraction40');
  listen(state,'shift40');listen(contact,'window40');
})();
