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

  const d=window.comovingData;
  function launch(){
    const c='motion42Plot',rows=d['comoving-speed'],r=rows[+val('dr42')];
    put('dr42Out',fmt(r.dr,5));
    const g=tauAxes(c,[0,2],[0,6],span(0,2,4),span(0,6,3,0),'%');
    g.paint([[0,0],...rows.map(p=>[100*p.dr,100*p.speed]),[2,0]],'#102720',0);
    g.paint(rows.map(p=>[100*p.dr,100*p.speed]),green,2);
    g.marker(100*r.dr);g.dot(100*r.dr,100*r.speed,white,5);
    report('motion42',pc(r.speed,3),[fmt(r.speed,5),fmt(299792.458*r.speed,0),'1/32'],
      t('Запуск при s = 3/2. При точном старте достаточно 0,05819c. В прежней схеме при b = 190 × 10⁻¹² и s = 1 места измерения сменялись со скоростью 24,95c. Один прибор не мог за ними следовать.',
      'Launch at s = 3/2. With zero radius error, 0.05819c suffices as a speed limit. In the earlier scheme at b = 190 × 10⁻¹² and s = 1, the prescribed locations shifted at 24.95c. No single sensor could follow them.'));
  }
  function bound(){
    const c='bound42Plot',rows=d['comoving-bound'],r=rows[+val('pos42')-96];
    put('pos42Out',fmt(r.x,5));
    const g=tauAxes(c,[.375,.91],[0,95],ticks([.4,.55,.7,.85],2),span(0,90,3,0),'X');
    g.paint(rows.map(p=>[p.x,p.base/1000]),violet,2);
    g.marker(r.x);g.dot(r.x,r.base/1000,white,5);
    report('bound42',fmt(r.base,0),['31/32–33/32','−1/4','1'],
      t('Только для 162 ≤ 10¹²b ≤ 280, (p₀, d₀) = (1, 0) и достаточно малой ненулевой записи A. Предел A не вычислен. При выборе радиуса на каждом уровне часов в той же задаче TV = 0.',
      'For 162 ≤ 10¹²b ≤ 280, (p₀, d₀) = (1, 0) and sufficiently small nonzero A. Its upper bound remains unknown. Prescribing the radius at every clock level gives TV = 0 for the same setup.'));
  }
  function meeting(){
    const c='meet42Plot',rows=d.comoving.filter(r=>r.angle===+val('angle42')),r=rows[+val('dt42')-1];
    put('dt42Out',fmt(r.t,3));
    const g=tauAxes(c,[0,3],[0,.8],span(0,3,3,0),span(0,.8,4),'');
    g.paint([[0,0],...rows.map(p=>[p.t,p.reach])],green,2);
    hline(g,0,3,r.span,violet);g.marker(r.t);g.dot(r.t,r.reach,white,4);
    report('meet42',r.passive===null?'—':fmt(r.passive,5)+'c',
      [fmt(r.reach,4)+'h',fmt(r.span,4)+'h',r.passive===null?'—':fmt(r.required,5)+'c'],
      r.passive===null?t('Оценка пути света пока недостаточна. Невозможность встречи не доказана.','The bound on light travel is insufficient here. Meeting may still be possible.'):
      t('Показаны достаточные скорости для однородного решения. При μΔτ = 2 строгий запас до 0,98c сохраняется для малых записей. Самогравитация посылок, наведение и реальный шум не рассчитаны.',
      'Sufficient speeds on the homogeneous solution. At μΔτ = 2, the strict margin below 0.98c persists for small inputs. Message self-gravity, guidance and real instrument noise remain open.'));
  }
  listen(launch,'dr42');listen(bound,'pos42');listen(meeting,'dt42','angle42');
})();
