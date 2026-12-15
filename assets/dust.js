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
  const data=window.dustData;
  const get=(key,name)=>data[key].filter(p=>p.name===name);
  function turn(){
    const name=val('dustName38'),k=+val('dustK38'),shape=val('shape38');
    const all=key=>get(key,name).filter(p=>p.series==='all'&&p.shape===shape);
    const r=all('dust-screen-turn').find(p=>p.k===k);
    const sig=all('dust-screen-sign'),s=sig.find(p=>p.stride===1);
    const size=get('dust-screen-size',name)[0];
    const points=[];
    for(const band of ['g','r']){
      const group=get('epochs-days',name).filter(p=>p.band===band&&p.mag!==null);
      const sorted=group.map(p=>p.mag).sort((a,b)=>a-b), n=sorted.length;
      const m=(sorted[(n-1)>>1]+sorted[n>>1])/2;
      for(const p of group)points.push([p.mjd,m-p.mag,band==='g'?green:violet]);
    }
    const bound=Math.ceil((Math.max(...points.map(p=>Math.abs(p[1])))+.08)*5)/5;
    const x0=Math.min(58000,s.b1)-20,x1=Math.max(61100,s.b4+s.width,...points.map(p=>p[0]))+20;
    const g=tauAxes('turn38Plot',[x0,x1],[-bound,bound],ticks(small('turn38Plot')?[58500,60500]:[58500,59000,59500,60000,60500,61000]),
      span(-bound,bound,4,2).map(([n])=>[n,fmt(-n,2)]),'MJD',48);
    for(const x of [s.b1,s.b2,s.b3,s.b4]){
      const hi=x+s.width;
      g.paint([[x,-bound],[hi,-bound],[hi,bound],[x,bound]],'#ffffff13',0);
    }
    for(const [x,y,c] of points)g.dot(x,y,c+'b0',1.65);
    g.marker(r.split);put('dustK38Out',k);
    report('turn38',r.drop+' / '+r.n,[fmt(r.extra,4),fmt(r.split,1),fmt(size.reach,2)],
      t('Отдельный тест с запасом 0,10 mag дал ','A separate sign test with a 0.10 mag guard found ')+
      s.k12+'/'+s.n12+' ('+s.band12+') '+t('и ','and ')+s.k34+'/'+s.n34+' ('+s.band34+'). '+
      (s.p_adj>=1?t('После поправки за поиск тест не исключает выбранную форму.','After accounting for the search, the test cannot exclude this shape.'):
        t('При фиксированном расписании, независимых симметричных ошибках и систематике до 0,05 mag после поправки за поиск p ≤ ','For fixed sampling, independent symmetric errors and systematic offsets up to 0.05 mag, the search-adjusted p ≤ ')+
        fmt(Math.ceil(s.p_adj*1e6)/1e6,6)+t('. При шаге от семи суток ограничение исчезает.','. With at least seven days between samples the test gives no constraint.')));
  }
  function law(){
    const name=val('lawName38'),gap=+val('lawGap38'),k=+val('lawK38'),rv=+val('rv38');
    const r=get('dust-screen',name).find(p=>p.series==='target'&&p.minutes===gap&&p.k===k&&p.rv===rv);
    const rows=get('night-colour-pairs',name).filter(p=>!gap||p.dt_min<=gap);
    const flux=m=>10**(.4*(20-m));
    const box=rows.map(p=>{
      const dr=k*p.re+r.hi,dg=k*p.ge+r.hi;
      return [flux(p.r),flux(p.g),flux(p.r+dr),flux(p.r-dr),flux(p.g+dg),flux(p.g-dg)];
    });
    const lo=i=>Math.max(0,Math.min(...box.map(v=>v[i]))*.94),hi=i=>Math.max(...box.map(v=>v[i]))*1.04;
    const a=lo(2),b=hi(3),d=lo(4),e=hi(5);
    const g=tauAxes('law38Plot',[a,b],[d,e],span(a,b,small('law38Plot')?3:5,1),span(d,e,4,2),'r',42);
    for(const [x,y,x0,x1,y0,y1] of box){
      g.paint([[x0,y],[x1,y]],'#bda0ff40');g.paint([[x,y0],[x,y1]],'#bda0ff40');
      g.dot(x,y,violet,1.9);
    }
    const left=Math.max(a,r.hr+(Math.max(0,d-r.hg)/r.c)**(1/r.q)),right=Math.min(b,r.hr+((e-r.hg)/r.c)**(1/r.q));
    const curve=Array.from({length:301},(_,i)=>{const x=left+(right-left)*i/300;return [x,r.hg+r.c*Math.max(0,x-r.hr)**r.q];});
    g.paint(curve,green,2);
    const ok=r.hi<=.05?t('Да','Yes'):r.lo>=.05?t('Нет','No'):t('Неясно','Unclear');
    report('law38',r.hi===0?'0':fmt(r.lo,6)+' – '+fmt(r.hi,6),[rows.length,fmt(r.q,3),ok],
      t('Постоянный поток g равен ','The fitted steady g flux is ')+fmt(r.hg,3)+t(', а r — ',', and r is ')+fmt(r.hr,3)+
      t('. Параметры фона могут быть неоднозначны. Изменение поглощения со временем произвольно.','. The background fit may be nonunique. The time history of extinction is free.'));
  }
  listen(turn,'dustName38','dustK38','shape38');
  listen(law,'lawName38','lawGap38','rv38','lawK38');
})();
