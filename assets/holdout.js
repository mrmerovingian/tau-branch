(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const d=window.holdoutData,ph=d['holdout-phase'],rules=d['holdout-selection'],power=d['holdout-injections'];
  const orbit=d['holdout-orbit'],coeff=[46,91].map(sec=>d['holdout-drift'].filter(q=>q.sector===sec));
  function train(){
    const mode=get('choice32'),r=rules[mode],q=ph[r.i],s=r.i*300+150;
    put('p32',fmt(r.p,4));put('b46',fmt(q.b46*100,4));put('b91',fmt(q.b91*100,4));
    put('time32',[Math.floor(s/3600),Math.floor(s/60)%60,s%60].map(n=>String(n).padStart(2,'0')).join(':'));
    const lines=[
      t('Фаза выбрана в секторе 46. Во втором секторе 4 положительных вклада, 5 отрицательных и 1 нулевой.','Sector 46 sets the phase. The second epoch contributes 4 positive blocks, 5 negative blocks and one zero.'),
      t('Некорректная оценка. Повторное использование второй эпохи даёт 188 ложных тревог из 1 024 при номинальных 5 %.','Invalid estimate. Reusing the second epoch gives 188 false alarms in 1,024 trials at a nominal 5%.'),
      t('Проверен сам максимум. В каждом опыте повторно выбирается лучшая из 288 общих фаз.','The maximum itself is tested. Every trial repeats the selection from all 288 shared phases.')
    ];
    put('rule32',lines[mode]);$('p32').style.color=mode===1?pink:green;
    const a=tauAxes('trainPlot',[0,24],[-.25,.25],ticks([0,6,12,18,24]),ticks([-.2,-.1,0,.1,.2],1),t('ч','h'),43);
    a.paint([[0,0],[24,0]],'#84848b');a.marker(s/3600);
    for(const [key,col] of [['b91',pink],['b46',green]]){
      a.paint(ph.map(v=>[(v.i+.5)/12,100*v[key]]),col,1.3);a.dot(s/3600,q[key]*100,col);
    }
  }
  function value(piece,x){
    const u=(x-piece.low)/(piece.high-piece.low);
    return 100*(piece.n0+u*piece.n1)/(piece.m0+u*(piece.m1+u*piece.m2));
  }
  const curves=coeff.map(parts=>parts.flatMap(p=>Array.from({length:11},(_,i)=>{
    const x=p.low+(p.high-p.low)*i/10;
    return [x,value(p,x)];
  })));
  function drift(){
    const x=get('delta32')/1000;
    put('delta32Out',fmt(x,3));put('acc32',fmt(1222*x,1)+t(' с',' s'));
    const a=tauAxes('driftPlot',[-.5,.5],[-.07,.07],ticks([-.5,-.25,0,.25,.5],2),ticks([-.06,-.03,0,.03,.06],2),t('с','s'),54);
    a.paint([[-.5,0],[.5,0]],'#84848b');a.marker(x);
    for(const j of [0,1]){
      const b=value(coeff[j].find(r=>r.low<=x&&x<=r.high),x),col=j?pink:green;
      put(j?'d91':'d46',fmt(b,5));
      if(j)put('direction32',b>0?'+':b<0?'−':'0');
      a.paint(curves[j],col,1.9);a.dot(x,b,col);
    }
  }
  function histogram(){
    const bins=new Array(1+Math.floor(10*(1+Math.max(...orbit.map(q=>q.peak))))).fill(0);
    orbit.forEach(q=>bins[Math.floor(10*(q.peak+1))]++);
    const max=Math.ceil(Math.max(...bins)/10)*10;
    const a=tauAxes('orbit32',[-1,bins.length/10-1],[0,max],ticks([-1,0,1,2]),ticks([0,max/2,max]),'Z');
    bins.forEach((y,i)=>{
      const x=i/10-1;
      a.paint([[x+.005,0],[x+.005,y],[x+.095,y],[x+.095,0]],purple,0);
    });
    a.paint([[orbit[0].peak,0],[orbit[0].peak,max]],'#fff',1.6);
  }
  function injection(){
    const i=get('amp32'),r=power[i];
    put('amp32Out',fmt(r.amplitude*100,2)+' %');put('hits32',r.all3+' / '+r.trials);
    for(const k of ['reject','timed','accurate'])put(k+'32',r[k]);
    const a=tauAxes('power32',[0,1.04],[0,295],ticks([0,.2,.4,.6,.8,1],1),ticks([0,72,144,216,288]),'%');
    a.marker(r.amplitude*100);
    for(const [key,col] of [['reject',purple],['all3',green]]){
      const pts=power.map(q=>[q.amplitude*100,q[key]]);
      a.paint(pts,col,1.8);pts.forEach(([x,y],j)=>a.dot(x,y,col,i===j?5:2.8));
    }
  }
  $('choice32').addEventListener('change',train);
  $('delta32').addEventListener('input',drift);$('amp32').addEventListener('input',injection);
  function draw(){train();drift();histogram();injection();}
  addEventListener('resize',draw);draw();
})();
