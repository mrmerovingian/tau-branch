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

  const d=window.predictiveData;
  const mean=a=>a.reduce((x,y)=>x+y,0)/a.length;
  const sign=(z,k=1)=>(z>0?'+':'')+pc(z,k);
  const prob=z=>z<.0001?z.toExponential(2).replace('.',t(',','.')).replace('e-','e−'):fmt(z,5);
  const scale=(lo,hi)=>[Math.floor(lo/5)*5,Math.ceil(hi/5)*5];
  const bar=(g,x,y,z,col)=>{
    g.paint([[x,y-z],[x,y+z]],col,1.3);g.dot(x,y,col,3.5);
  };
  function seasons(){
    const id='frames43',c=id+'Plot',band=val('optBand43'),key=val('optMode43');
    const sets=['selection','profile'].map(k=>d['j0209-'+k+'-years'].filter(q=>q.band===band));
    const a=sets.flat(),yr=sets[key==='profile'?1:0];
    const [lo,hi]=scale(Math.min(...a.map(q=>1000*(q.flux-q.err)))-1,Math.max(...a.map(q=>1000*(q.flux+q.err)))+1);
    const g=tauAxes(c,[2017.7,2024.3],[lo,hi],span(2018,2024,small(c)?3:6,0),span(lo,hi,4,1),'',46);
    g.marker(2019.5);
    sets.forEach((rows,j)=>{
      const chosen=rows===yr,col=j?violet:green,shift=j ? .07 : -.07;
      g.paint(rows.map(q=>[q.year+shift,1000*q.flux]),col,chosen?2:1,chosen?[]:[3,3]);
      rows.forEach(q=>bar(g,q.year+shift,1000*q.flux,1000*q.err,col));
    });
    const f=yr.map(q=>q.flux*1000);
    const early=mean(f.slice(0,2)),late=mean(f.slice(2));
    report(id,sign(late/early-1,2),[sign(f[1]/f[0]-1),fmt(early),fmt(late)],
      t('Сплошная линия показывает выбранный метод. В ','The solid line marks the selected method. At ')+
        d['j0209-profile-change'].find(r=>r.band===band&&r.mode==='all').larger+
        t(' из 112 контрольных точек неба поток изменился не меньше, чем у J0209 при оценке по профилю. Сравниваются модули изменений.',
          ' of 112 sky positions the absolute change in flux was at least as large as that of J0209 measured by the profile fit.'));
  }
  function missed(){
    const id='missing43',c=id+'Plot',band=val('missBand43'),y=+val('year43');
    put('year43Out',y);
    const rows=d['j0209-selection'].filter(q=>q.year===y&&q.band===band).sort((a,b)=>a.mjd-b.mjd);
    const get=arr=>1000*mean(arr.map(q=>q.flux));
    const group=a=>a.length?fmt(get(a)):'—';
    const hit=rows.filter(q=>q.detected),miss=rows.filter(q=>!q.detected);
    const [lo,hi]=scale(Math.min(0,...rows.map(q=>1000*(q.flux-q.err))),Math.max(...rows.map(q=>1000*(q.flux+q.err)))+1);
    const g=tauAxes(c,[.5,10.5],[lo,hi],ticks([1,3,5,7,9,10]),span(lo,hi,4,1),'',46);
    hline(g,.5,10.5,get(rows));
    rows.forEach((q,i)=>bar(g,i+1,1000*q.flux,1000*q.err,q.detected?green:pink));
    report(id,hit.length+' / 10',[group(rows),group(hit),group(miss)],
      t('Без записи цели при наличии яркой опоры — ','Target missing with the bright reference present on ')+miss.filter(r=>r.refcat).length+
      t(' из 10 кадров. Средние рассчитаны по пикселям одним методом, включая слабые измерения.',' of 10 frames. All means use the same pixel method, including faint measurements.'));
  }
  function mixture(){
    const id='mixture43',c=id+'Plot',floor=+val('noise43')/100,priors=['fixed','nodes','log','linear'];
    const rows=priors.map(key=>d['dust-radii-mixture'].find(q=>q.prior===key&&q.floor===floor&&q.k===(['fixed','nodes'].includes(key)?1:floor===.01?8:4)));
    const k=priors.indexOf(val('prior43')),m=rows[k];
    const g=tauAxes(c,[.4,4.6],[0,20],ticks([1,2,3,4]),span(0,20,4,0),'%');
    rows.forEach((q,j)=>{
      g.paint([[j+1,0],[j+1,q.tail*100]],k===j?violet:'#6b6972',small(c)?14:30);
      if(k===j)g.dot(j+1,q.tail*100,white,3);
    });
    hline(g,.4,4.6,5);
    report(id,prob(m.tail),[fmt(m.q),m.n,sign(m.excess)],
      t('Превышение — средняя ошибка прогноза в долях ранней медианы своей полосы. Изменение весов меняет вывод при прежних наблюдениях.',
      'Excess is the mean observed minus predicted flux in units of each band’s early median. Different weights change the conclusion on the same data.'));
  }
  function heat(){
    const id='heat43',c=id+'Plot',a=+val('r43')/10,when=val('dates43');
    put('r43Out',fmt(a,1));
    const match=r=>r.method===val('method43')&&r.when===when&&r.r===a;
    const m=d['dust-radii-frames'].find(q=>q.kind==='grid'&&match(q)),p=d['dust-radii-frames-flux'].filter(match);
    const g=tauAxes(c,[59000,60600],[.36,1.32],span(59000,60600,small(c)?2:4,0),span(.4,1.2,4),'',40);
    [1,2].forEach(b=>{
      const col=b===1?green:violet,rows=p.filter(q=>q.band===b);
      g.paint(rows.map(q=>[q.mjd,q.pred]),col,2);
      rows.forEach(q=>g.dot(q.mjd,q.flux,col,3.7));
    });
    report(id,fmt(m.difference),[m.above+' / 18',prob(m.tail),sign(m.excess)],
      t('Отрицательная разность означает, что модель с независимым нагревом лучше предсказывает эти эпохи. Причина подъёма остаётся открытой. Ультрафиолетовый поток не измерен.',
      'A negative score favours independent heating for these epochs. The rise remains unexplained. The ultraviolet flux was not measured.'));
  }
  listen(seasons,'optBand43','optMode43');listen(missed,'missBand43','year43');
  listen(mixture,'noise43','prior43');listen(heat,'method43','dates43','r43');
})();
