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
  const data=window.infraredData;
  const get=(key,name)=>data[key].filter(x=>x.name===name);
  const percent=m=>100*(1-10**(-.4*m));
  const pc=m=>fmt(percent(m),1)+' %';
  function visits(){
    const name=val('irName38'), i=val('irBand38'),j=+val('irEpoch38');
    const rows=get('infrared',name);
    const ch=get('infrared-change',name).find(r=>r.band==='W'+i);
    const ref=rows[ch.start-1]['w'+i],r=rows[j-1], y=p=>ref-p['w'+i];
    const low=Math.floor((Math.min(...rows.map(p=>ref-p['hi'+i]))-.07)*5)/5;
    const high=Math.ceil((Math.max(...rows.map(p=>ref-p['lo'+i]))+.07)*5)/5;
    const g=tauAxes('visits38Plot',[.4,21.6],[low,high],ticks([1,5,9,13,17,21]),
      span(low,high,4,2).map(([n])=>[n,fmt(-n,2)]),t('№','No.'),49);
    g.paint([[1,0],[21,0]],'#9999a0',1,[3,5]);
    for(const p of rows){
      const x=p.visit,c=x===j?green:violet;
      g.paint([[x,ref-p['hi'+i]],[x,ref-p['lo'+i]]],c,1.4);
      if([ch.start,ch.end].includes(x)){g.dot(x,y(p),white,6);g.dot(x,y(p),'#09090a',5);}
      g.dot(x,y(p),c,x===j?4.8:3);
    }
    g.marker(j);put('irEpoch38Out',j);
    report('visits38',fmt(100*10**(.4*y(r)),1)+' %',[fmt(r.mjd,1),r.n+' / '+r.total,fmt(r['w'+i],3)],
      t('За два года, между визитами ','Over two years, between visits ')+ch.start+t(' и ',' and ')+ch.end+
      t(', поток упал на ', ', flux fell by ')+pc(ch.delta)+t('. Наибольший спад от той же даты составил ','. The largest decline from the same visit was ')+pc(ch.peak)+'.');
  }
  function compare(){
    const name=val('levelName38'),width=+val('width38'),e=+val('err38')/100;
    const s=[...get('infrared-match',name).filter(r=>r.width===width),...get('infrared-change',name)];
    const bands=['g','r','W1','W2'], rows=bands.map(b=>s.find(r=>r.band===b));
    const lower=rows.map(p=>percent(p.lo-2*e)), upper=rows.map(p=>percent(p.hi+2*e));
    const low=Math.floor((Math.min(0,...lower)-2)/10)*10,high=Math.ceil((Math.max(...upper)+2)/10)*10;
    const g=tauAxes('compare38Plot',[-.5,3.5],[low,high],bands.map((b,i)=>[i,b]),span(low,high,5,0),'%',37);
    for(const [i,p] of rows.entries()){
      const c=i<2?green:violet;
      g.paint([[i,lower[i]],[i,upper[i]]],c,1.5);
      for(const v of [lower[i],upper[i]])g.paint([[i-.075,v],[i+.075,v]],c,1.5);
      g.dot(i,percent(p.delta),c,5);
    }
    const min=lower[2]>0?Math.max(0,1-upper[1]/lower[2]):0;
    put('err38Out','±'+fmt(e,2));
    report('compare38',fmt(Math.floor(min*10000)/100,2)+' %',rows.slice(0,3).map(p=>pc(p.delta)),
      t('В W2 снижение составило ','The W2 decline was ')+pc(rows[3].delta)+
      t('. Для расчёта постоянной доли использованы W1 и r. Нижняя граница округлена вниз.','. The steady fraction uses W1 and r. The lower bound is rounded down.'));
  }
  function order(){
    const name=val('rankName38'), mode=val('rankMode38'),w=+val('rankWidth38'),k=+val('rankErr38');
    const rows=get('ordering',name).filter(r=>r.mode===mode), row=(u,i)=>rows.find(x=>x.k===i&&x.width===u);
    const ref=row(w,0),r=row(w,k);
    const g=tauAxes('order38Plot',[0,63],[-.006,.111],ticks([5,10,20,35,60]),ticks([0,.025,.05,.075,.1],3),t('сут','d'),50);
    g.paint([[0,.05],[63,.05]],white,1,[4,5]);
    for(const p of rows.filter(p=>p.k===0)){
      const x=p.width, y=row(x,k).e;
      g.paint([[x,p.e],[x,y]],'#9f9fa9',1.2);g.dot(x,p.e,'#9797a1',4);g.dot(x,y,green,3);
    }
    g.marker(w);g.dot(w,r.e,green,5);
    const note=r.cycle?t('Ограничивающий цикл визитов ','Limiting cycle of visits ')+r.cycle.split('|').join(' → ')+
      ' → '+r.cycle.split('|')[0]+t(' по полосам ',' in ')+r.links.split('|').join(', ')+'.':
      t('В этих интервалах дополнительный допуск не нужен.','No extra allowance is required for these intervals.');
    report('order38',fmt(r.e,5),[r.n,r.drop5,fmt(ref.e,5)],note+t(' При удалении целых визитов число исключений минимально для допуска 0,05 mag.','The number omitted is the minimum at 0.05 mag when dropping whole visits.'));
  }
  listen(visits,'irName38','irBand38','irEpoch38');
  listen(compare,'levelName38','width38','err38');
  listen(order,'rankName38','rankMode38','rankWidth38','rankErr38');
})();
