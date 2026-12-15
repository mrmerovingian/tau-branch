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

  const d=window.budgetData,lg=Math.log10;
  const filtered=(table,id)=>d[table].filter(v=>v.p===+val(id));
  const narrow=(a,b,k)=>fmt(Math.floor(a*10**k)/10**k,k)+'–'+fmt(Math.ceil(b*10**k)/10**k,k);
  const short=x=>x>=10000||x&&x<.001?exp(x):fmt(x,3);
  function energy(){
    const id='energy45',rows=filtered('slice-energy','goal45').filter(v=>v.excess===+val('exc45')),r=rows[+val('scale45')];
    put('scale45Out','10^'+r.j);
    const g=tauAxes(id+'Plot',[0,70],[-140,12],ticks([0,20,40,60,70]),ticks([-130,-100,-70,-40,-10,10]),'lg L',44);
    line(g,rows,v=>v.j,v=>lg(v.vacuum),violet);
    line(g,rows,v=>v.j,v=>lg(v.necessary),green);
    g.marker(r.j);g.dot(r.j,lg(r.necessary),green);
    report(id,exp(r.necessary),[exp(r.vacuum),exp(r.h),'1.30e−4'.replace('.',t(',','.'))],
      t('Для двух сдвигов одной подготовки даже произвольное измерение не обходит этот предел. Состояния с разными флуктуациями требуют другого расчёта.',
      'No measurement can evade this limit for two shifts of the same preparation. States with different fluctuations require a separate analysis.'));
  }
  function gravity(){
    const id='gravity45',rows=filtered('slice-gravity','gravGoal45').filter(v=>v.fraction===+val('fraction45'));
    const r=rows[-4-val('eps45')],x=v=>lg(v.eps);
    put('eps45Out',exp(r.eps));
    const g=tauAxes(id+'Plot',[-21,-1],[9,21],ticks([-21,-16,-11,-6,-1]),ticks([10,12,14,16,18,20]),'lg ε');
    line(g,rows,x,u=>lg(u.critical),green);g.marker(x(r));g.dot(x(r),lg(r.critical),green);
    report(id,exp(r.at46),[exp(r.rho),exp(r.budget),exp(r.critical)],
      t('При меньшей амплитуде прибору пришлось бы внести больше энергии, чем допускает выбранная геометрия. Этот тест предполагает, что энергию не компенсируют другие поля.',
      'At smaller amplitudes the meter would deposit more energy than the selected geometry permits. This test assumes other fields do not cancel the required contribution.'));
  }
  function shift(){
    const id='shift45',rows=filtered('shift-energy','shiftGoal45'),r=rows[+val('shiftT45')-4];
    put('shiftT45Out',fmt(r.t,3));
    const top=r.p===.95?1.3:3;
    const g=tauAxes(id+'Plot',[.5,2],[-top*.04,top],ticks([.5,1,1.5,2],1),span(0,top,4,2),'t',45);
    if(r.gaussian!==null)line(g,rows,u=>u.t,u=>u.gaussian,violet);
    line(g,rows,u=>u.t,u=>u.hi,green);g.marker(r.t);
    rows.forEach(u=>g.dot(u.t,u.hi,green,r.t===u.t?5:2.2));
    report(id,r.lo===r.hi?'0':narrow(r.lo,r.hi,5),[fmt(r.lo,8),fmt(r.hi,8),r.gaussian===null?'∞':fmt(r.gaussian,5)],
      t('При сдвиге вакуума оптимальная точность ','For displaced vacuum optimal accuracy is ')+pc(r.vacuum,2)+
      t('. Дополнительная энергия сдвига ','. The displacement adds ')+fmt(r.signal,4)+' ℏΩ.'+
      (r.p===1?t(' Нужна негауссова подготовка.',' A non-Gaussian preparation is required.'):''));
  }
  function loss(){
    const id='loss45',rows=d['shift-loss'].filter(u=>u.t===+val('lossT45')&&u.n===+val('reserve45')),r=rows[+val('trans45')];
    put('trans45Out',pc(r.eta,0));
    const g=tauAxes(id+'Plot',[0,100],[48,102],ticks([0,25,50,75,100]),ticks([50,60,70,80,90,100]),'%',42);
    band(g,rows,u=>u.eta*100,u=>u.best*100,u=>u.top*100,green);
    line(g,rows,u=>u.eta*100,u=>u.vacuum*100,pink,1.5);
    g.marker(100*r.eta);g.dot(100*r.eta,r.best*100,green);g.dot(100*r.eta,r.top*100,white,3);
    const L=-Math.log(1-.9**2);
    report(id,r.eta===0?'50 %':narrow(r.best*100,r.top*100,2)+' %',[pc(r.vacuum,2),pc(r.homodyne,2),pc(Math.floor(r.witness*1e4)/1e4,2)],
      t('Для точности 95 % доля прошедшей мощности должна составлять не менее ','For 95% accuracy transmitted power must be at least ')+pc(L/(L+r.t*r.t),2)+
      t('. При ненулевых потерях 100 % на шкале означает округление.','. A displayed 100% at nonzero loss is rounding.'));
  }
  function memory(){
    const id='memory45',rows=d['lineage-budget'].filter(u=>u.target===+val('chainGoal45')),r=rows[+val('depth45')];
    put('depth45Out',r.n);
    const x=u=>lg(u.n);
    const g=tauAxes(id+'Plot',[0,6],[0,18],[[0,'1'],[2,'100'],[4,'10⁴'],[6,'10⁶']],ticks([0,3,6,9,12,15,18]),'n');
    line(g,rows,x,u=>u.copy_cost/u.n,pink);
    line(g,rows,x,u=>u.open_total/u.n,violet);
    line(g,rows,x,u=>u.per,green);
    g.marker(x(r));g.dot(x(r),r.per,green);
    report(id,short(r.total),[fmt(r.per,3),r.copies,pc(r.four,3)],
      t('При стандартных измерениях суммарная цена ','Fixed meters cost ')+short(r.copy_cost)+
      t(' ℏΩ. Без известного заранее срока построенная схема тратит ',' ℏΩ in total. The open-ended protocol spends ')+short(r.open_total)+
      t(' ℏΩ и достигает точности ',' ℏΩ and reaches ')+pc(r.open_success,3)+'.');
  }
  listen(energy,'goal45','scale45','exc45');listen(gravity,'gravGoal45','fraction45','eps45');
  listen(shift,'shiftGoal45','shiftT45');listen(loss,'lossT45','reserve45','trans45');
  listen(memory,'chainGoal45','depth45');
})();
