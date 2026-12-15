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
  const data=window.reverbData;
  const pairs=['gW1','gW2','rW1','rW2'],bands=pairs.map((k,i)=>[i,k[0]+'·'+k.slice(1)]);
  const byPair=(key,name,pair)=>data[key].filter(r=>r.name===name&&r.optical+r.ir===pair);
  const pc=(v,d=1)=>fmt(100*v,d)+' %';
  const days=t(' сут',' d');
  const xt=id=>ticks(small(id)?[-500,0,500]:[-500,-250,0,250,500]);
  const values=(prefix,id)=>{
    const name=val(prefix+'Name39'),pair=val(prefix+'Pair39'),mix=+val(prefix+'Mode39'),x=+val(id)*10;
    const sets=['reverb','reverb-mix'].map(key=>byPair(key,name,pair));
    const series=sets[mix], r=series.find(p=>p.lag===x);
    const best=byPair((mix?'reverb-mix':'reverb')+'-summary',name,pair)[0];
    put(id+'Out',fmt(x,0));
    return {name,pair,mix,x,sets,series,r,best};
  };
  function lag(){
    const {name,pair,mix,x,sets,series,r,best}=values('lag','delay39');
    const ys=sets.flat().map(p=>p.score),lo=Math.floor(Math.min(...ys)-.5),hi=Math.ceil(Math.max(.1,...ys)+.5);
    const g=tauAxes('lag39Plot',[-615,615],[lo,hi],xt('lag39Plot'),span(lo,hi,4,1),days,46);
    g.paint([[-600,0],[600,0]],'#aaaab0',1,[4,4]);
    for(const i of [1-mix,mix])g.paint(sets[i].map(p=>[p.lag,p.score]),i?violet:green,i===mix?2.1:1.5);
    g.marker(x);g.dot(best.best,best.score,white,6);g.dot(best.best,best.score,'#101014',4);
    g.dot(x,r.score,mix?violet:green,3.6);
    const checks=byPair('reverb-checks',name,pair).filter(p=>p.variant.startsWith('drop')).map(p=>p.best);
    const msg=mix?t('Равенство весов относится к переменности звёздной величины. Оно не задаёт долю света от каждого источника.',
       'The equal weights describe magnitude variability. They do not set the light fractions of the two components.'):
       t('Если убрать один визит, максимум лежит от ','Leaving one visit out moves the maximum between ')+fmt(Math.min(...checks),0)+t(' до ',' and ')+fmt(Math.max(...checks),0)+days+'.';
    report('lag39',fmt(best.best,0),[fmt(best.p_zero,5),fmt(r.p,5),r.near+' / 13'],
      msg+' '+t('В расчёте ','Using ')+best.n_optical+t(' оптических дат. Для независимых рядов p = ',' optical dates. For independent series p = ')+fmt(best.p_ind,6)+'.');
  }
  function sim(){
    const {name,pair,x,series,r,best}=values('sim','true39');
    const l=data['echo-physics-lag'].find(d=>d.name===name&&d.epoch===1&&d.band===pair.slice(1));
    const g=tauAxes('samples39Plot',[-615,615],[-3,103],xt('samples39Plot'),ticks([0,25,50,75,100]),days,34);
    g.paint([[l.lo,-3],[l.hi,-3],[l.hi,103],[l.lo,103]],'#ffffff13',0);
    g.marker(x);
    for(const [key,c] of [['hit',green],['alias',pink]]){
      g.paint(series.map(p=>[p.lag,p[key]*100]),c,1.8);g.dot(x,r[key]*100,c,4.2);
    }
    report('samples39',pc(r.hit),[pc(r.alias),pc(r.power),pc(best.zero_alias)],
      t('По первой спектральной эпохе ориентир составляет ','The first spectrum gives a reference lag of ')+fmt(l.lag,0)+days+
      t('. С учётом разброса связи со светимостью — от ','. Including scatter in the luminosity relation, the range is ')+fmt(l.lo,0)+t(' до ',' to ')+fmt(l.hi,0)+days+'.');
  }
  function decision(){
    const name=val('testName39'),pair=val('testPair39'),mix=+val('testMode39');
    const g=tauAxes('decision39Plot',[-.45,3.45],[48,102],bands,ticks([50,65,80,95]),'%',30);
    g.paint([[-.45,95],[3.45,95]],white,1,[3,5]);
    let pick;
    for(const [i,k] of pairs.entries()){
      const rows=byPair('echo-test',name,k);
      g.paint(rows.map(p=>[i,p.accuracy*100]),'#aaaab4',1.3);
      for(const p of rows){
        if(k===pair&&p.mix===mix){pick=p;g.dot(i,p.accuracy*100,white,7);}
        g.dot(i,p.accuracy*100,p.mix?violet:green,4.6);
      }
    }
    report('decision39',pc(pick.accuracy,3),[pick.lag,fmt(pick.tv,5),pc(1-pick.accuracy,3)],
      t('Сдвиг взят из оценки по светимости с округлением до 10 суток. Точность относится к двум заданным распределениям. Это не вероятность наличия эха.',
        'The lag follows the luminosity estimate rounded to 10 days. Accuracy refers to the two specified distributions. It is not the probability of an echo.'));
  }
  function heat(){
    const name=val('heatName39'),band=val('heatBand39'),e=val('tolerance39'),mode=val('history39');
    const records=data['echo-physics'].filter(r=>r.name===name&&r.band===band&&String(r.e)===e);
    const rows=Array.from(el('history39').options,o=>records.find(p=>p.model===o.value));
    const r=rows.find(q=>q.model===mode),fit=data['echo-physics-fit'].find(q=>q.name===name);
    const labels=[[0,'2–3'],[1,'±1'],[2,'±2'],[3,'1–3']];
    const g=tauAxes('heat39Plot',[-.5,3.5],[-4,213],labels,ticks([0,50,100,150,200]),'%',37);
    g.paint([[-.5,100],[3.5,100],[3.5,213],[-.5,213]],'#ff88bf0d',0);
    for(const [i,p] of rows.entries()){
      const y=Math.min(200,100*p.cmin),c=p.cmin>1?pink:green;
      g.paint([[i-.22,0],[i+.22,0],[i+.22,y],[i-.22,y]],p===r?c:c+'75',0);
      if(p===r)g.dot(i,y,white,4);
    }
    g.paint([[-.5,100],[3.5,100]],white,1,[3,4]);
    const direct=fmt(Math.floor(10000*r.direct)/100,2)+' %';
    const amount=r.cmin>10?'> 1 000 %':fmt(Math.floor(10000*r.cmin)/100,2)+' %';
    report('heat39',amount,[fmt(r.span,2),direct,fmt(fit.T_hot,0)],
      (r.cmin>1?t('Выбранного диапазона нагрева недостаточно. ','The selected heating range is too narrow. '):t('Эта граница не исключает тепловой отклик. ','This bound allows a thermal response. '))+
      t('В примере для обеих полос тёплая и холодная пыль перехватывают ','In the two-band example warm and cool dust intercept ')+
      pc(fit.cover,2)+t(' и ',' and ')+pc(fit.cover_cool,2)+t(' света. Проверены только два визита.',' of the light. Only two visits are fitted.'));
  }
  listen(lag,'lagName39','lagPair39','lagMode39','delay39');
  listen(sim,'simName39','simPair39','simMode39','true39');
  listen(decision,'testName39','testPair39','testMode39');
  listen(heat,'heatName39','heatBand39','tolerance39','history39');
})();
