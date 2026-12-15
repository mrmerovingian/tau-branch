(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const data=window.paletteData,pts=data['dense-observed'],cycle=86400;
  function limit(){
    const j=get('jitter'),r=data.integrated.filter(q=>q.jitter===j),p=r[get('period')],P=p.period;
    const original=data.beacon.find(q=>q.period===P&&q.jitter===j);
    const label=P%3600===0?fmt(P/3600)+t(' ч',' h'):P%60===0?fmt(P/60)+t(' мин',' min'):fmt(P)+t(' с',' s');
    put('periodOut',label);put('fluxLimit',p.bp?fmt(p.bp/100,2)+' %':t('Нет границы','Unbounded'));
    $('fluxLimit').style.color=p.bp?green:pink;
    put('nCells',p.intervals?fmt(p.intervals):'—');
    put('whole',original.upper?fmt(Math.ceil(10000*(10**(.4*original.upper)-1))/100,2)+' %':'—');
    const X=Math.log10;
    const g=tauAxes('fluxPlot',[X(50),X(110000)],[0,10],[60,600,6000,86400].map(q=>[X(q),fmt(q)]),ticks([0,2,4,6,8,10]),t('с','s'));
    g.marker(X(P));
    for(const q of r){
      const x=X(q.period);
      if(q.bp){
        if(q===p)g.dot(x,q.bp/100,'#ffffff',6);
        g.dot(x,q.bp/100,green,q===p?4:3);
      }else for(const sign of [-1,1])g.paint([[x-.045,1+.29*sign],[x+.045,1-.29*sign]],'#ff637d',q===p?3:2);
    }
  }
  function day(){
    const start=get('phase'),hr=start/60,hh=x=>String(x).padStart(2,'0');
    put('phaseOut',hh(Math.floor(hr))+':'+hh(start%60));
    const g=tauAxes('dayPlot',[0,24],[0,3000],ticks([0,6,12,18,24]),ticks([0,1000,2000,3000]),t('ч','h'),50);
    for(const [a,b] of [[hr,Math.min(24,hr+12)],[0,Math.max(0,hr-12)]]){
      if(b>a)g.paint([[a,0],[b,0],[b,3000],[a,3000]],green+'2f',0);
    }
    g.marker(hr);g.marker((hr+12)%24);
    let full=0,mixed=0;
    for(const p of pts){
      const y=p.hjd-2458000,x=(y%1)*24,s=(x*3600-start*60+cycle)%cycle;
      const d=Math.abs(s-cycle/4),z=Math.min(d,cycle-d),q=Math.max(0,Math.min(30,cycle/4+15-z));
      if(q===30)full++;else if(q>0)mixed++;
      g.dot(x,y,q?green:purple+'ba',1.7);
    }
    put('hits',fmt(full+mixed)+' / 1190');put('full',full);put('mixed',mixed);
  }
  function colour(){
    const band=$('band').value,unit=$('unit').value,choice=$('policy').value;
    const r=(choice==='raw'?data['night-plane']:data.palette).filter(p=>p.band===band&&p.unit===unit&&(choice==='raw'||p.policy===choice));
    const controls=r.filter(p=>p.sample==='controls'),target=r.filter(p=>p.sample==='all'),n=controls.length;
    const m=Math.max(...controls.map(p=>p.radius)),M=Math.max(...target.map(p=>p.radius));
    const mags=unit==='mag',d=mags?6:5;
    put('controls',fmt(m,d));put('withQ',fmt(M,d));put('raised',target.filter((p,i)=>p.radius>controls[i].radius).length+' / '+n);
    const g=tauAxes('colourPlot',[0,n+1],[0,mags ? .032 : 2.4],ticks([1,50,100,n]),
      mags?ticks([0,.01,.02,.03],2):ticks([0,.5,1,1.5,2],1),t('№','N'),50);
    g.paint([[0,m],[n+1,m]],'#eeeeef',1,[3,4]);
    controls.forEach((p,i)=>{
      const z=target[i].radius;
      g.dot(i+1,p.radius,green,1.8);
      if(z>p.radius){
        g.paint([[i+1,p.radius],[i+1,z]],pink,1.5);g.dot(i+1,z,pink,2.1);
      }
    });
  }
  for(const [id,f] of [['phase',day],['period',limit],['jitter',limit],['band',colour],['policy',colour],['unit',colour]])$(id).addEventListener('input',f);
  function draw(){limit();day();colour();}
  addEventListener('resize',draw);draw();
})();
