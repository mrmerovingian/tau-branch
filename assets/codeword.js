(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const d=window.codewordData,bits=d['codeword-bits'].filter(r=>r.idx===0);
  const observed=[46,91].map(s=>bits.filter(r=>r.sector===s).sort((a,b)=>a.bit-b.bit));
  const signs=observed.map(row=>row.map(p=>p.estimate>0?'0':'1').join(''));
  function decode(){
    const p=d.codeword.find(k=>k.idx===0&&k.word===get('word34'));
    put('word34Out',p.word);put('errors34',(p.errors46+p.errors91)+' / 30');
    put('letter34',p.bits.slice(0,4));put('miss4634',p.errors46+' / 15');put('miss9134',p.errors91+' / 15');
    const grid=$('wordGrid34');
    grid.replaceChildren();
    for(const [name,seq] of [[t('Код','Code'),p.bits],['46',signs[0]],['91',signs[1]]]){
      const row=document.createElement('div');row.setAttribute('role','row');
      const label=document.createElement('span');label.setAttribute('role','rowheader');
      label.textContent=name;row.append(label);
      for(let j=0;j<seq.length;j++){
        const cell=document.createElement('span');cell.setAttribute('role','cell');
        cell.textContent=seq[j];
        if(grid.children.length)cell.className=seq[j]===p.bits[j]?'agree':'differ';
        row.append(cell);
      }
      grid.append(row);
    }
  }
  function graph(){
    const g=tauAxes('bitPlot34',[.4,15.6],[-.4,.4],ticks([1,4,8,12,15]),ticks([-.4,-.2,0,.2,.4],1),'',42);
    g.paint([[.4,0],[15.6,0]],'#eee',1);
    for(let i=0;i<2;i++)for(const p of observed[i]){
      const x=p.bit+(i?1:-1)*.14,v=p.estimate*100;
      g.paint([[x,0],[x,v]],i?purple:green,2);g.dot(x,v,i?purple:green,2.7);
    }
  }
  function inject(){
    const rows=d['codeword-power'].filter(v=>v.model===$('simulation34').value);
    const j=get('alpha34'),p=rows[j];
    put('alpha34Out',fmt(p.alpha*100,2)+' %');put('hits34',p.accepted+' / '+p.trials);
    put('attempts34',p.trials);put('decoded34',p.decoded);put('accepted34',p.accepted);
    const axis=[0,4,7,9,11,13].map(i=>[i,fmt(rows[i].alpha*100,rows[i].alpha<.01&&i?1:0)]);
    const g=tauAxes('hitPlot34',[0,13],[0,100],axis,ticks([0,25,50,75,100]),'%',42);g.marker(j);
    for(const [key,col] of [['decoded',purple],['accepted',green]]){
      const curve=rows.map((r,i)=>[i,100*r[key]/r.trials]);
      g.paint(curve,col,1.6);
      for(const pt of curve)g.dot(...pt,col,pt[0]===j?4:2.3);
    }
  }
  function bounds(){
    const key=$('boundMode34').value;
    const fixed=key.startsWith('fixed');
    const rows=fixed?d['codeword-limit'].filter(r=>r.rho===Number(key.slice(-1))):d['codeword-selection'].filter(r=>r.mode===key);
    const upper=Math.max(...rows.map(r=>r.upper));
    put('limit34',fmt(100*upper,4)+' %');
    put('lawNote34',key==='sign91'?t('Только сектор 91. Условное распределение ошибок не меняется при независимой смене знака восьми блоков. Фаза могла быть выбрана по сектору 46.','Sector 91 only. The conditional error law must be invariant under independent sign flips of eight blocks. Sector 46 may have been used to choose phase.'):
      key==='gauss91'?t('Только сектор 91. Допускается выбор фазы по первой серии при условной гауссовой модели для второй.','Sector 91 only. Choosing the phase from the first series is allowed under the conditional Gaussian model for the second.'):
      key==='scan288'?t('Оба сектора. Это предел для фазы 245 с поправкой за её выбор из 288 вариантов в гауссовой модели. Для неизвестной фазы нужен максимум по сетке.','Both sectors. The Gaussian bound at phase 245 accounts for selection among 288 phases. An unknown phase requires the maximum across the grid.'):
      t('Оба сектора и заданная фаза. Гауссов шум со смесью шести ковариаций. Дополнительная дисперсия вдоль шаблона ограничена долей ρ от базовой.','Both sectors with fixed phase. Gaussian noise uses a mixture of six covariances. Extra variance along the template is bounded by ρ times the baseline.'));
  }
  function phase(){
    const j=get('phaseIndex34'),rows=d.codephase,p=rows[j];
    const percent=y=>fmt(100*y,4)+' %';
    const clock=[Math.floor(p.offset/3600),Math.floor(p.offset%3600/60),p.offset%60];
    put('phaseIndexOut34',j);
    put('phaseClock34',clock.map(v=>String(v).padStart(2,'0')).join(':'));
    put('phaseFixed34',percent(p.upper));put('phaseAdj34',percent(p.upper288));
    put('phaseBlocks34',p.blocks46+' / '+p.blocks91);
    const g=tauAxes('phasePlot34',[0,287],[0,.82],ticks([0,72,144,216,287]),ticks([0,.2,.4,.6,.8],1),'',40);
    g.marker(j);
    for(const [key,col] of [['upper288',purple],['upper',green]]){
      g.paint(rows.map(r=>[r.phase,100*r[key]]),col,1.1);
      g.dot(j,100*p[key],col,4);
    }
  }
  $('phaseIndex34').addEventListener('input',phase);
  $('word34').addEventListener('input',decode);$('alpha34').addEventListener('input',inject);
  $('simulation34').addEventListener('change',inject);$('boundMode34').addEventListener('change',bounds);
  addEventListener('resize',()=>{graph();inject();phase();});decode();graph();inject();bounds();phase();
})();
