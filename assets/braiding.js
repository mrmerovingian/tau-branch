(() => {
  'use strict';
  const $=id=>document.getElementById(id), val=id=>Number($(id).value);
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const put=(id,s)=>{$(id).textContent=s;};
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(v=>[v,fmt(v,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';
  const data=window.braidingData.braiding;
  const xlabels=[[.01,t('0,01','0.01')],...ticks([.5,1,1.3],1)];
  const paintZone=(a,lo,hi,color)=>a.paint([[.01,lo],[1.3,lo],[1.3,hi],[.01,hi]],color,0);

  function path(){
    const p=data[val('epoch')-10],h=p.HR;
    put('epochOut',fmt(p.s,3));
    put('clock',fmt(p.t,5));put('radius',fmt(p.R,4));put('expansion',fmt(h,4));
    const phase=h < -1?t('Оба фронта сжимаются','Both shrink'):
      h > 1?t('Оба фронта растут','Both grow'):t('Один фронт растёт','One grows');
    put('phase',phase);
    $('phase').style.color=h < -1?pink:h > 1?green:'#eee';
    document.querySelectorAll('[data-s]').forEach(b=>b.setAttribute('aria-pressed',Number(b.dataset.s)===val('epoch')));
    const a=tauAxes('spherePlot',[.01,1.3],[-2,2.3],xlabels,ticks([-2,-1,0,1,2]),'s');
    paintZone(a,-2,-1,pink+'1c');paintZone(a,1,2.3,green+'1c');
    for(const b of [-1,1])a.paint([[.01,b],[1.3,b]],b===1?green:pink,1,[5,5]);
    a.paint(data.map(q=>[q.s,q.HR]),'#efeff6',2.1);
    a.marker(p.s);a.dot(p.s,h,purple,5);
    const c=tauAxes('conePlot',[.01,1.3],[0,1.05],xlabels,ticks([0,.5,1],1),'s');
    c.paint([[.01,1],[1.3,1]],'#babaca',1,[5,5]);
    c.paint(data.map(q=>[q.s,q.cs2]),purple,2.3);
    c.marker(p.s);c.dot(p.s,p.cs2,'#fff');
    put('readTime',fmt(data.at(-1).t,6));put('limitTime','≈ '+fmt(.144784,6));
  }

  function bit(){
    const sign=val('word'),err=val('uncertainty'),gap=3-err;
    put('uncertaintyOut',fmt(err,1));
    put('verdict',gap<0?t('Не определён','Inconclusive'):t('Бит ','Bit ')+(sign===1?'1':'0'));
    const a=tauAxes('bitPlot',[-7,7],[-.6,1.6],ticks([-6,-3,0,3,6]),ticks([0,1]),'');
    a.marker(0);
    for(const z of [-1,1]){
      const y=z===1?1:0,h=z===sign?5:2,color=(z===1?green:pink)+(z===sign?'ff':'90');
      a.paint([[z*gap,y],[z*6.8,y]],color,h);
      a.paint([[z*6.2,y+.12],[z*6.8,y],[z*6.2,y-.12]],color,2);
      a.dot(z*gap,y,color,6);a.dot(z*gap,y,'#070709',3);
    }
  }
  for(const b of document.querySelectorAll('[data-s]'))b.addEventListener('click',()=>{
    $('epoch').value=b.dataset.s;path();
  });
  $('epoch').addEventListener('input',path);
  $('uncertainty').addEventListener('input',bit);
  $('word').addEventListener('change',bit);
  function render(){path();bit();}
  addEventListener('resize',render);render();
})();
