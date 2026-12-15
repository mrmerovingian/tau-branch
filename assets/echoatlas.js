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
  const data=window.echoatlasData,cat=data['echo-sample'],lags=data['echo-sample-lag'];
  const fmtLag=d=>d===null?'—':fmt(d,0);
  const labels=o=>o.id+' · '+o.sdss;
  const both=cat.map(o=>[o,...['W1','W2'].map(b=>lags.find(p=>p.id===o.id&&p.band===b))])
    .filter(([o,a,b])=>a?.adc&&b?.adc&&a.jav&&b.jav&&a.raw&&b.raw);
  function sample(){
    const method=val('method40'),group=val('group40');
    const rows=both.filter(([o])=>group==='all'||(group==='analog'?o.alias===1:group==='sample'+o.sample));
    const r=data['echo-sample-order'].find(p=>p.method===method&&p.group===group);
    if(rows.length!==r.n)throw new Error('Catalogue keys');
    const step=(small('sample40Plot')?[30,100,500,2000]:[30,60,100,200,500,1000,2000,4000]).map(n=>[Math.log10(n),String(n)]);
    const lim=[1.35,3.72];
    const g=tauAxes('sample40Plot',lim,lim,step,step,'',42);
    g.paint(lim.map(k=>[k,k]),white,1,[4,4]);
    for(const [,p,q] of rows){
      const x=p[method],y=q[method];
      const clear=x+p[method+'_plus']<y-q[method+'_minus']||x-p[method+'_minus']>y+q[method+'_plus'];
      g.dot(Math.log10(x),Math.log10(y),(y>x?green:y<x?violet:white)+(clear?'ff':'75'),clear?3.7:2.3);
    }
    report('sample40',r.pos+' / '+r.n,[r.neg,r.strict_pos,fmt(r.q50,3)],
      t('Медианы задержек W1 и W2 составляют ','Median W1 and W2 delays are ')+fmt(r.med1,Number.isInteger(r.med1)?0:1)+t(' и ',' and ')+fmt(r.med2,Number.isInteger(r.med2)?0:1)+days+'. '+
      (group==='analog'?t('Отбор по красному смещению и светимости.','Matched by redshift and luminosity.'):t('Разброс включает различия в светимости и красном смещении.','Redshift and luminosity both vary across the sample.')));
  }
  function populate(id,objects,chosen){
    const box=el(id);
    box.replaceChildren(...objects.map(o=>new Option(labels(o),o.id)));
    if(objects.some(o=>String(o.id)===chosen))box.value=chosen;
  }
  populate('id40',cat,'2582316');
  function object(){
    const obj=cat.find(p=>String(p.id)===val('id40')),method=val('pick40');
    const bands=lags.filter(p=>p.id===obj.id),ms=['raw','adc','jav'];
    const items=bands.flatMap(p=>ms.flatMap((m,j)=>p[m]===null?[]:[{
      x:j+(p.band==='W1'?-.105:.105),v:p[m],lo:p[m]-p[m+'_minus'],hi:p[m]+p[m+'_plus'],m,
      c:p.band==='W1'?green:violet
    }]));
    const start=Math.min(0,...items.map(p=>p.lo)),end=Math.max(1,...items.map(p=>p.hi)),pad=(end-start)*.07;
    const g=tauAxes('object40Plot',[-.48,2.48],[start-pad,end+pad],[[0,'I'],[1,'II'],[2,'III']],span(start,end,4,0),days,46);
    for(const p of items){
      const color=p.c+(p.m===method?'ff':'93');
      g.paint([[p.x,p.lo],[p.x,p.hi]],color,1.7);
      for(const y of [p.lo,p.hi])g.paint([[p.x-.04,y],[p.x+.04,y]],color,1.7);
      if(p.m===method)g.dot(p.x,p.v,white,6);
      g.dot(p.x,p.v,p.c,4);
    }
    const delays=['W1','W2'].map(b=>bands.find(p=>p.band===b)?.[method]??null);
    report('object40',delays.map(fmtLag).join(' / '),[fmt(obj.z,3),fmt(obj.logL,2),obj.nopt],
      obj.sdss+t(' · Медиана оптического потока ',' · Median optical flux ')+fmt(obj.opt,3)+t(' мЯн.',' mJy.'));
  }
  function contrast(){
    const r=data['echo-contrast'].find(p=>p.id===val('short40'));
    const o=cat.find(q=>q.id===r.id);
    const a=r.upper1,b=r.lower2,B=b*(+val('cap40'))/100;
    const f=t=>b*(t-a)/(a*(t-b)),limit=b/a;
    const g=tauAxes('contrast40Plot',[1.25*b,5*b],[1,f(1.25*b)+.03],
      span(1.25*b,5*b,small('contrast40Plot')?2:4,0),span(1,f(1.25*b),4,3),days,48);
    hline(g,1.25*b,5*b,limit);
    g.paint(Array.from({length:376},(_,i)=>{const t=b*(125+i)/100;return [t,f(t)];}),green,2);
    g.marker(B);g.dot(B,f(B),green,4);
    put('cap40Out',fmt(B,2));
    report('contrast40',fmt(f(B),4),[r.gap,fmt(r.num/r.den,3),pc(r.gap/B,2)],
      o.sdss+t(' · В пределах одной ошибки W1 ≤ ',' · Within one quoted error W1 ≤ ')+a+days+', W2 ≥ '+b+days+'.');
  }
  el('short40').addEventListener('change',()=>{el('id40').value=val('short40');object();});
  listen(contrast,'short40','cap40');
  function direction(){
    const ok=p=>p.band===val('leadBand40')&&p.lag===+val('offset40')&&p.width===+val('width40');
    const r=data['echo-sample-scan'].find(p=>p.group==='all'&&ok(p)),rows=data['echo-sample-direction'].filter(ok);
    const grid=ticks([-1,-.5,0,.5,1],1);
    const g=tauAxes('direction40Plot',[-1.05,1.05],[-1.05,1.05],grid,grid,'ρ',42);
    g.paint([[-1,-1],[1,1]],white,1,[4,4]);
    for(const p of rows)g.dot(p.after,p.before,p.before>p.after?green+'bf':violet+'bf',3.1);
    report('direction40',r.rho_pos+' / '+r.n,[fmt(r.before,3),fmt(r.after,3),r.pos1],
      t('Последнее число показывает, для скольких ядер ранний поток сохраняет преимущество по числу согласованных пар при любых сдвигах измерений в пределах одной ошибки.',
        'The last count uses a separate test. Earlier light must retain more concordant pairs for all shifts within one reported error.'));
  }
  const records=data['echo-sample-windows'];
  function updateList(){
    const ids=new Set(records.filter(p=>p.band===val('seriesBand40')).map(p=>p.id));
    populate('seriesId40',cat.filter(o=>ids.has(o.id)),val('seriesId40')||'2582316');
  }
  function series(){
    const rows=records.filter(p=>p.band===val('seriesBand40')&&String(p.id)===val('seriesId40')).sort((a,b)=>a.mjd-b.mjd);
    const n=rows.length;
    el('visit40').max=n-1;
    const i=+val('visit40'),r=rows[i];
    const curves=[['b',green],['a',violet],['ir',white]].map(([k,c])=>{
      const avg=rows.reduce((s,p)=>s+p[k],0)/n;
      const sd=Math.sqrt(rows.reduce((s,p)=>s+(p[k]-avg)**2,0)/n)||1;
      return [c,rows.map((p,j)=>[j+1,(p[k]-avg)/sd])];
    });
    const M=Math.ceil(Math.max(...curves.flatMap(([,xy])=>xy.map(p=>Math.abs(p[1])))));
    const xt=ticks(Array.from({length:n},(_,j)=>j+1).filter((x,j)=>j%Math.ceil(n/(small('series40Plot')?6:12))===0));
    const g=tauAxes('series40Plot',[.75,n+.25],[-M-.15,M+.15],xt,span(-M,M,4,1),'',43);
    g.marker(i+1);
    for(const [c,xy] of curves){
      g.paint(xy,c,1.6);for(const [j,y] of xy)g.dot(j,y,c,j===i+1?4.4:2.6);
    }
    put('visit40Out',fmt(r.mjd,1));
    report('series40',fmt(r.ir,4),[fmt(r.b,4),fmt(r.a,4),fmt(r.err,4)],
      t('Визит ','Visit ')+(i+1)+' / '+n+t('. В оптике до визита ','. Optical measurements before ')+r.nb+t(', после ', ', after ')+r.na+'.');
  }
  updateList();el('seriesBand40').addEventListener('change',updateList);
  listen(sample,'method40','group40');listen(object,'id40','pick40');
  listen(direction,'leadBand40','offset40','width40');listen(series,'seriesId40','seriesBand40','visit40');
})();
