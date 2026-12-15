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
  const data=window.differenceData, rows=data['paired-readout'], ray=data.focusing;
  const at=()=>rows[+val('pos37')-96];
  function path(){
    const r=at();
    put('pos37Out',fmt(r.x,4));
    put('v37',fmt(Math.ceil(1000*Math.max(r.v_ref,r.v_signal))/1000,3));
    put('ref37',fmt(-.125,3));put('meeting37',fmt(.375,3));put('when37',fmt(.25));
    const g=tauAxes('routes37',[-.57,1.09],[-1.49,0],ticks([-.5,0,.5,1],1),
      [0,.25,.5,.75,1,1.25].map(y=>[-y,fmt(y,2)]),'x',43);
    g.paint([[.49,-1.49],[1.09,-1.49],[1.09,0],[-.57,0],[-.57,-.43]],'#8ce5bd0e',0);
    g.paint([[.49,-1.49],[-.57,-.43]],'#ccc',1.4,[5,4]);
    const end=[.375,-.25];
    for(const dx of [-1,1])g.paint([end,[end[0]+dx*.71,-.96]],'#676774',1,[2,4]);
    for(const [x,c] of [[-.125,violet],[r.x,green]]){
      const zone=[[x-1/32,-33/32],[x+1/32,-33/32],[x+1/32,-31/32],[x-1/32,-31/32],[x-1/32,-33/32]];
      g.paint(zone,c+'36',0);g.paint(zone,c,1.5);
      g.paint([[x,-1],end],c,2.1);
      g.dot(x,-1,c,4);
    }
    g.dot(...end,white,5);
    const exceed=+val('skew37'),delay=+val('jitter37');
    const getMargin=d=>d.base-640*exceed-160*delay;
    put('skew37Out',exceed);put('jitter37Out',delay);
    const m=getMargin(r);
    put('marginOut37',m>0?fmt(m/1000,3):t('Нет гарантии','No bound'));
    put('marginNote37',m>0?t('Если измерять четыре плотности отдельно, для каждой достаточно ошибки меньше ',
      'For four separate density measurements, each absolute error must be below the sufficient threshold of ')+
      fmt(m/4000,5)+' × 10⁻⁹ A b H∞³.':
      t('Для таких допусков этой оценки недостаточно. Попробуйте сместить датчик наружу или улучшить согласование.',
        'The chosen tolerances exhaust the bound. Move the signal sensor outwards or reduce the mismatch.'));
    const a=tauAxes('accuracyPlot37',[.375,.90625],[-17,18],ticks([.4,.5,.6,.7,.8,.9],1),ticks([-16,-8,0,8,16]),'X',33);
    a.paint([[.375,0],[.90625,0]],white,1,[5,4]);
    a.marker(r.x);
    a.paint(rows.map(d=>[d.x,d.base/1000]),green,2);
    a.paint(rows.map(d=>[d.x,getMargin(d)/1000]),violet,2);
    a.dot(r.x,m/1000,violet,4.5);
  }
  function energy(){
    const r=ray[val('ray37')];
    put('ray37Out',fmt(r.eta,4));put('neg37',fmt(r.negative,4));put('plus37',fmt(r.positive,4));
    put('cost37',fmt(r.cost,5));put('band37',fmt(ray[464].cost-ray[142].cost,5));
    const wide=el('energyPlot37').clientWidth>350;
    const g=tauAxes('energyPlot37',[-.2,.78],[-2.4,6.8],ticks(wide?[-.2,0,.2,.4,.6,.75]:[-.2,0,.2,.4,.6],wide?2:1),ticks([-2,0,2,4,6]),'η',29);
    g.paint([[-.058,-2.4],[.264,-2.4],[.264,6.8],[-.058,6.8]],'#bd9cff17',0);
    g.paint([[-.2,0],[.78,0]],'#dadae5',1);
    g.paint(ray.map(d=>[d.eta,d.cost]),green,2.1);
    for(const i of [142,464])g.dot(ray[i].eta,ray[i].cost,violet,4);
    g.marker(r.eta);g.dot(r.eta,r.cost,white,4.5);
  }
  for(const [id,i] of [['near37',96],['edge37',176],['far37',232]]){
    el(id).addEventListener('click',()=>{el('pos37').value=i;
      if(id==='edge37'){el('skew37').value=10;el('jitter37').value=10;}
      path();});
  }
  for(const [id,i] of [['rayStart37',142],['rayEnd37',464],['rayRead37',973]]){
    el(id).addEventListener('click',()=>{el('ray37').value=i;energy();});
  }
  el('accuracyPlot37').addEventListener('click',e=>{
    el('pos37').value=96+Math.round(136*(e.offsetX-33)/(e.currentTarget.clientWidth-77));path();
  });
  el('energyPlot37').addEventListener('click',e=>{
    el('ray37').value=Math.round(980*(e.offsetX-29)/(e.currentTarget.clientWidth-73));energy();
  });
  listen(path,'pos37','skew37','jitter37');listen(energy,'ray37');
})();
