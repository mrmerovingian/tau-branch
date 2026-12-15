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
  const data=window.vacuumData;
  function trace(){
    const mode=val('traceKind38'), i=+val('moment38');
    const sample=data['cubic-trace-certificate'].filter(r=>r.mode===mode);
    const points=data['cubic-trace'],p=sample[0];
    const error=r=>r.R+p.constant+p.euler*r.E4+p.box*r.boxR+p.extra*(mode==='K'?r.TK:r.r6);
    const limit=Math.ceil(Math.max(...points.map(r=>Math.abs(error(r))))/20)*20;
    const bound={conformal:480,kinetic:406,K:32.5}[mode];
    const g=tauAxes('trace38Plot',[-.21,.51],[-limit,limit],
      ticks(small('trace38Plot')?[-.2,0,.2,.4]:[-.2,-.1,0,.1,.2,.3,.4,.5],1),span(-limit,limit,4,0),'η',49);
    for(const y of [-p.floor,p.floor])g.paint([[-.199,y],[.5,y]],'#aaaaaf',1,[3,4]);
    g.paint(points.map(r=>[r.eta,error(r)]),violet,1.6);
    for(const r of sample)g.dot(r.eta,r.residual,white,4);
    const r=points[i+199];g.marker(r.eta);g.dot(r.eta,error(r),green,5);
    put('moment38Out',fmt(r.eta,3));
    report('trace38','> '+fmt(bound,mode==='K'?1:0),[fmt(r.R,1),fmt(error(r),1),sample.length],
      t('На выбранных точках лучшая максимальная ошибка равна примерно ','On these events the best maximum error is about ')+fmt(p.floor,2)+
      t('. Даже при свободном выборе коэффициентов все точки одновременно согласовать нельзя.','. Even freely varying the constant coefficients cannot fit them all.'));
  }
  const power=n=>Array.from(String(n),c=>c==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]).join('');
  function fields(){
    const exp=+val('scale38'), d=val('species38')==='D';
    const base=d ? .0045 : .003, y=x=>2*x+Math.log10(base);
    const g=tauAxes('fields38Plot',[0,49],[-6,100],ticks([0,12,24,36,48]),ticks([0,20,40,60,80,100]),'log L',29);
    g.paint([[0,y(0)],[48,y(48)]],green,2);g.marker(exp);g.dot(exp,y(exp),white,5);
    put('scale38Out','10'+power(exp)+' ℓₚ');
    const unit='10'+power(exp-35);
    const threshold='> '+(exp===0?fmt(base,4):exp===1?fmt(base,2):fmt(base*1000,1)+' × 10'+power(2*exp-3));
    report('fields38',threshold,['10'+power(exp),fmt(1.616,3)+' × '+unit,fmt(base,4)],
      t('Одно поле допускает масштаб меньше ','One field requires a scale below ')+fmt(Math.ceil(100/Math.sqrt(base))/100,2)+
      t(' ℓₚ. Число частиц в каждом поле произвольно.',' ℓₚ. Occupation numbers in each field are unrestricted.'));
  }
  listen(trace,'moment38','traceKind38');listen(fields,'scale38','species38');
})();
