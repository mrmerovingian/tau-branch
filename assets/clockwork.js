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
  const data=window.clockworkData;
  const rows=(table,id)=>data['clock-search'+table].filter(p=>p.name===val(id+'Name40'));
  function tone(){
    const r=rows('-summary','tone')[0],items=rows('','tone'),p=items[+val('freq40')-20];
    const toX=p=>p.k/12;
    const g=tauAxes('tone40Plot',[0,101],[-.5,24],ticks([0,25,50,75,100]),ticks([0,5,10,15,20]),'',32);
    hline(g,0,101,r.cut,pink);g.paint(items.map(q=>[toX(q),q.score]),green,1.3);
    g.marker(toX(p));g.dot(r.best/12,r.score,white,6.4);g.dot(r.best/12,r.score,'#111116',4.7);g.dot(toX(p),p.score,violet,3.2);
    put('freq40Out',fmt(p.period,3));
    report('tone40',fmt(r.p_both,4),[fmt(r.period,2),fmt(p.score,3),fmt(p.amplitude,4)],
      t('Для одной заранее заданной частоты пика p = ','For a single prespecified frequency at this peak p = ')+fmt(r.p_single,6)+
      t('. После перебора по одному ядру p = ','. After searching one nucleus p = ')+fmt(r.p_mc,4)+'.');
  }
  el('toneName40').addEventListener('change',()=>{el('freq40').value=rows('-summary','tone')[0].best;});
  const models=['fast','base','slow','white'];
  function noise(){
    const cases=rows('-checks','noise'),r=cases.find(p=>p.model===val('law40')),robust=rows('-robust','noise')[0];
    const g=tauAxes('noise40Plot',[-.5,3.5],[0,101],[[0,'100'],[1,'300'],[2,'900'],[3,t('Нет','Off')]],ticks([0,25,50,75,100]),'',34);
    for(const [j,key] of models.entries()){
      const p=cases.find(q=>q.model===key);
      g.paint([[j-.22,0],[j+.22,0],[j+.22,p.score],[j-.22,p.score]],p===r?violet:violet+'66',0);
      if(p===r)g.dot(j,p.score,white,4);
    }
    hline(g,-.5,3.5,r.cut,pink);
    report('noise40',fmt(r.period,2),[fmt(r.score,2),fmt(r.opt_period,2),fmt(r.p_forecast,4)],
      t('В основной модели при раздельной нормировке оптики и ИК-остатка p = ','Under the primary model, scaling optical and residual IR data separately gives p = ')+fmt(robust.p_both,4)+
      t('. При случайной смене знаков контрастов p = ','. Random contrast sign flips give p = ')+fmt(robust.p_flip_both,4)+'.');
  }
  function detect(){
    const series=rows('-power','detect').filter(p=>p.period===+val('period40')),p=series[+val('amplitude40')];
    const g=tauAxes('detect40Plot',[-.002,.082],[-3,104],ticks([0,.02,.04,.06,.08],2),ticks([0,25,50,75,100]),'mag',34);
    g.marker(p.amplitude);
    for(const [key,color,rad] of [['detect',green,5],['recover',violet,3]]){
      g.paint(series.map(q=>[q.amplitude,100*q[key]]),color,2);
      for(const q of series)g.dot(q.amplitude,100*q[key],color,q===p?rad:2);
    }
    put('amplitude40Out',fmt(p.amplitude));
    report('detect40',pc(p.detect),[pc(p.recover),pc(series[0].detect),p.draws],
      t('При той же полуамплитуде для второго ядра доля обнаружений составляет ','At this semi-amplitude the detection rate in the other nucleus is ')+
      pc(data['clock-search-power'].find(q=>q.name!==p.name&&q.amplitude===p.amplitude&&q.period===p.period).detect)+'.');
  }
  listen(tone,'toneName40','freq40');listen(noise,'noiseName40','law40');listen(detect,'detectName40','period40','amplitude40');
})();
