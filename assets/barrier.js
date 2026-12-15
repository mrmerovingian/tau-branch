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
  const data=window.barrierData;
  const F=data['einstein-frame'];
  const xy=(id,a,b)=>ticks(small(id)?a:b,1);
  const number=x=>x>=.001?fmt(x,4):fmt(x*1e6,2)+' × 10⁻⁶';
  function ark(){
    const tag=val('case39'), rows=data.barrier.filter(p=>p.tag===tag);
    const cert=data['barrier-bounds'].find(p=>p.tag===tag);
    const row=rows[Math.round((rows.length-1)*val('arcTime39')/1000)];
    const g=tauAxes('arc39Plot',[-.22,.62],[-.03,.415],xy('arc39Plot',[-.2,0,.2,.4,.6],[-.2,-.1,0,.1,.2,.3,.4,.5,.6]),ticks([0,.1,.2,.3,.4],1),'η',34);
    g.marker(0);
    g.paint([[-.22,0],[.62,0]],'#96969c',1);
    const last=rows.findIndex(p=>p.y<0),p=rows[last-1],q=rows[last];
    const b=p.eta+p.y*(q.eta-p.eta)/(p.y-q.y);
    const points=rows.slice(0,last).map(p=>[p.eta,p.y]).concat([[b,0]]);
    g.paint(points,'#bd9cff15',0);g.paint(points,violet,2.3);
    g.paint([[b,0],...rows.slice(last).map(p=>[p.eta,p.y])],'#94949b',1.4);
    g.dot(cert.start,0,white,4);g.dot(b,0,white,4);
    g.paint([[row.eta,0],[row.eta,row.y]],green,1,[3,3]);g.dot(row.eta,row.y,green,5);
    put('arcTime39Out',fmt(row.eta,3));
    const radius=F[Math.round(row.eta*1000)+200].R;
    report('arc39',fmt(Math.floor(cert.lo*10000)/10000,4)+' – '+fmt(Math.ceil(cert.hi*10000)/10000,4),
      [fmt(row.y,5),fmt(row.slope,3),fmt(radius,3)],
      t('Численный нуль при η ≈ ','Numerical zero at η ≈ ')+fmt(b,6)+
      t('. Второй нуль возникает до η = 0,60. Время считывания η ≈ 0,773.','. The second zero occurs before η = 0.60. Readout is at η ≈ 0.773.'));
  }
  function counter(){
    const x=+val('beta39')/10;
    const A=u=>1.662-(u<0?-447:-445)*u/1000;
    const B=u=>1.407-(u<0?686:687)*u/1000;
    const g=tauAxes('counter39Plot',[-9.5,9.5],[-5.3,8],ticks([-8,-4,0,4,8]),ticks([-4,-2,0,2,4,6,8]),'10³q',30);
    g.paint([[-9.5,0],[9.5,0],[9.5,-5.3],[-9.5,-5.3]],'#ffffff10',0);
    for(const [f,c] of [[A,green],[B,violet]]){
      g.paint([-9,0,9].map(q=>[q,f(q)]),c,2.3);g.dot(x,f(x),c,5);
    }
    g.marker(x);put('beta39Out',fmt(x,1));
    const bound=Math.floor(Math.max(A(x),B(x))*1000)/1000;
    report('counter39',fmt(bound,3),[fmt(A(x),3),fmt(B(x),3),t('Нет','No')],
      t('Вклад поправки имеет разные знаки в A и B. В их взвешенной сумме q сокращается точно. На графике показаны консервативные оценки.',
        'The correction has opposite signs in A and B. It cancels exactly in a weighted sum. The graph shows conservative bounds.'));
  }
  function frame(){
    const r=F[+val('frameTime39')];
    const g=tauAxes('frame39Plot',[-.21,.79],[-5.9,.98],xy('frame39Plot',[-.2,0,.3,.6],[-.2,0,.2,.4,.6,.7]),ticks([-5,-4,-3,-2,-1,0]),'η',33);
    g.marker(r.eta);
    for(const [key,c] of [['F_regular',violet],['F_zero',green],['cap',white]]){
      g.paint(F.map(p=>[p.eta,Math.log10(p[key])]),c,key==='cap'?1.4:2,key==='cap'?[3,3]:[]);
      g.dot(r.eta,Math.log10(r[key]),c,3.8);
    }
    put('frameTime39Out',fmt(r.eta,3));
    report('frame39',number(r.cap),[number(r.F_zero),number(r.F_regular),fmt(r.R,2)],
      t('Для указанного старта на фоновом луче верхняя граница F при считывании составляет около 8,84 × 10⁻⁶. Использовано нулевое условие энергии в системе Эйнштейна.',
        'At readout on the background ray, the upper bound on F is about 8.84 × 10⁻⁶ for the stated start and the Einstein-frame null energy condition.'));
  }
  listen(ark,'arcTime39','case39');listen(counter,'beta39');listen(frame,'frameTime39');
})();
