(() => {
  'use strict';
  const el=id=>document.getElementById(id);
  const value=id=>Number(el(id).value);
  const show=(id,s)=>{el(id).textContent=s;};
  const t=(ru,en)=>document.documentElement.lang==='ru'?ru:en;
  const num=(x,d=2)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const mass=m=>m.toLocaleString(t('ru-RU','en-US'),{maximumSignificantDigits:3})+' M☉';
  const green='#8ce5bd', violet='#bd9cff', pink='#ff88bf';
  const source=window.dawnData;
  const ticks=(arr,d)=>arr.map(x=>[x,num(x,d)]);
  let positions=[];
  function draw(){
    const seed=value('seed36'), eps=value('eff36'), start=value('start36');
    const match=d=>d.seed===seed && d.eps===eps;
    const rows=source.dawn.filter(match);
    const idx=value('object36'), obj=rows[idx];
    const soft=rows.filter(d=>d.soft_cap>1).length;
    show('require36',rows.filter(d=>d.cap>1).length+' / 31');
    show('z36',num(obj.z));show('mag36',num(obj.M1450));show('cap36',num(obj.cap,3));
    show('one36Dawn',t('Время роста — ','Growth interval is ')+num(obj.dt,1)+
      t(' млн лет. При λ ≤ 1 на всём пути минимальная начальная масса составляет примерно ',' Myr. Keeping λ ≤ 1 throughout requires a minimum seed of about ')+mass(obj.seed_min)+'.');
    show('soft36',t('Если снизить log₁₀ L на 0,30 и z на 0,10, превышение потребуется для ',
      'Reducing log₁₀ L by 0.30 and z by 0.10 leaves ')+soft+t(' из 31. Это проверка чувствительности.',' of 31 above the limit. This is a sensitivity test.'));
    const w=el('samplePlot36').clientWidth;
    const hi=Math.max(1.2,Math.ceil(Math.max(...rows.map(x=>x.cap))*2+.2)/2);
    const yTicks=hi>2?[0,1,2,3]:[0,.5,1,1.5,2].filter(x=>x<=hi);
    const g=tauAxes('samplePlot36',[6.55,7.85],[0,hi],
      ticks(w<365?[6.6,7,7.4,7.8]:[6.6,6.8,7,7.2,7.4,7.6,7.8],1),ticks(yTicks,hi>2?0:1),'z',32);
    g.paint([[6.55,1],[7.85,1]],'#fafafa',1,[5,4]);
    positions=rows.map(d=>[32+(d.z-6.55)*(w-76)/1.3,
      12+(1-d.cap/hi)*(el('samplePlot36').clientHeight-39)]);
    for(const d of rows)g.dot(d.z,d.cap,d.cap>1?pink:green,3.4);
    g.dot(obj.z,obj.cap,'white',7);g.dot(obj.z,obj.cap,'#0e0e10',5);
    g.dot(obj.z,obj.cap,obj.cap>1?pink:green,3);
    const lines=source['dawn-growth'].filter(d=>match(d)&&d.start===start);
    const sel=value('line36'), active=lines[sel];
    show('mass36',num(active.logM));
    show('mean36',num(active.mean,3));show('now36',num(active.now,3));
    show('elapsed36',num(active.dt,1));
    show('crit36',t('Для зародыша ','For a seed of ')+mass(seed)+
      t(' при λ ≤ 1 предельная эффективность составляет около ',' with λ ≤ 1 the efficiency limit is about ')+num(100*active.critical_efficiency,2)+
      t(' %. При выбранной эффективности ','%. At the selected efficiency of ')+num(100*eps,1)+
      t(' % минимальная начальная масса равна ','% the minimum seed mass is ')+mass(active.seed_min)+'.');
    const top=Math.max(1.2,Math.ceil(Math.max(...lines.map(x=>x.high))*2+.2)/2);
    const step=top>3?1:.5;
    const ys=Array.from({length:Math.floor(top/step)+1},(_,i)=>i*step);
    const p=tauAxes('growthPlot36',[.5,5.5],[0,top],ticks([1,2,3,4,5],0),ticks(ys,step===1?0:1),'#',33);
    p.paint([[.5,1],[5.5,1]],'#fafafa',1,[5,4]);
    p.marker(sel+1);
    lines.forEach((d,i)=>{
      const x=i+1, r=i===sel?5:3.5;
      p.paint([[x,d.low],[x,d.high]],violet,2);
      for(const y of [d.low,d.high])p.paint([[x-.07,y],[x+.07,y]],violet,1.5);
      p.dot(x,d.mean,violet,r);p.dot(x,d.now,green,r);
    });
  }
  el('samplePlot36').addEventListener('click',e=>{
    const dist=positions.map(([x,y])=>Math.hypot(x-e.offsetX,y-e.offsetY));
    el('object36').value=dist.indexOf(Math.min(...dist));draw();
  });
  el('growthPlot36').addEventListener('click',e=>{
    el('line36').value=Math.max(0,Math.min(4,Math.floor((e.offsetX-33)*5/(e.currentTarget.clientWidth-77))));draw();
  });
  for(const id of ['seed36','eff36','start36','object36','line36'])el(id).addEventListener('change',draw);
  addEventListener('resize',draw);draw();
})();
