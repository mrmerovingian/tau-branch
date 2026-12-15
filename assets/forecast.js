(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const d=window.forecastData,percent=(v,k=2)=>fmt(100*v,k)+' %';
  function limits(){
    const q=d.forecast.find(r=>r.idx===0&&r.tests===get('trials33')&&r.rho===get('extra33'));
    put('upper33',percent(q.upper,4));put('needed33',percent(q.injection,4));put('critical33',fmt(q.critical,3));put('actual33',fmt(q.t,3));
    const g=tauAxes('contrast33',[0,2],[-2,28],ticks([0,.5,1,1.5,2],1),ticks([0,5,10,15,20,25]),'%');
    g.paint([[0,q.critical],[2,q.critical]],pink,1.5,[5,2]);
    g.paint(d['forecast-injection'].map(v=>[100*v.alpha,v.t]),green,2);
    g.marker(q.injection*100);g.dot(q.injection*100,q.critical,'white');
  }
  function rates(){
    const points=d['forecast-power'].filter(r=>r.kind+r.hours===$('kernel33').value&&r.rho===get('add33'));
    const p=points[get('amplitude33')];
    put('amplitude33Out',percent(p.alpha));put('frequency33',percent(p.fixed/p.trials));
    const g=tauAxes('power33',[0,2],[0,100],ticks([0,.5,1,1.5,2],1),ticks([0,25,50,75,100]),'%',40);
    g.marker(p.alpha*100);
    for(const [key,col] of [['naive',pink],['fixed',green],['family',purple]]){
      put(key+'33',percent(p[key]/p.trials));
      const curve=points.map(r=>[r.alpha*100,100*r[key]/r.trials]);
      g.paint(curve,col,1.7);
      for(const pt of curve)g.dot(...pt,col,pt[0]===p.alpha*100?4:2);
    }
  }
  function coverage(){
    const bands=d['forecast-coverage'].filter(x=>x.window===get('window33'));
    for(const q of bands)put(q.band+'33',q.pairs);
    put('covered33',bands.reduce((v,k)=>v+k.crossed,0)+' / '+bands.reduce((v,k)=>v+k.pairs,0));
    put('near33',fmt(Math.min(...bands.map(x=>x.clearance)),2)+t(' с',' s'));
  }
  for(const [id,fn] of [['trials33',limits],['extra33',limits],['kernel33',rates],['add33',rates],['window33',coverage]])$(id).addEventListener('change',fn);
  $('amplitude33').addEventListener('input',rates);
  function draw(){limits();rates();coverage();}
  addEventListener('resize',draw);draw();
})();
