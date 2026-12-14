(() => {
  'use strict';
  const $=id=>document.getElementById(id),ru=document.documentElement.lang==='ru';
  const set=(id,x)=>{$(id).textContent=x;};
  const fmt=(x,n=1)=>x.toFixed(n).replace('.',ru?',':'.');
  const pct=x=>x<1&&x>.9995?'>99'+(ru?',':'.')+'9%':x>0&&x<.0005?'<0'+(ru?',':'.')+'1%':fmt(x*100)+'%';
  const ticks=vs=>vs.map(x=>[x,String(x)]);
  const mint='#8ce5bd',violet='#bd9aff',pink='#ff85c6';
  const correct=d=>50+50*d;
  function tree(){
    const k=+$('arity').value,p=+$('open').value,e=+$('noise').value,n=+$('generation').value;
    const {series,threshold}=window.reconstruction;
    const rows=series(k,p/100,e/100,100),r=rows[n];
    const {lambda,bound}=threshold(k,p,e);
    const points=window.memoryData.memory.filter(a=>a.k===k&&a.p===p/100&&a.error===e/100);
    set('chance',p+'%');set('err',e+'%');set('n',n);set('lambda',fmt(lambda,6).replace(/0+$/,'').replace(/[.,]$/,''));
    const floor=correct(bound);
    set('limit',bound===0?'50%':bound===1?'100%':floor<50.01?'> 50%':'≥ '+fmt(Math.floor(floor*100)/100,2)+'%');
    const required=.25/(1-e/50)**(2*n);
    const display=required>=1e6?required.toExponential(2).replace('.',ru?',':'.'):required.toLocaleString(ru?'ru-RU':'en-US',{maximumFractionDigits:2});
    const possible=r.hi>=.5&&Number.isFinite(required);
    set('required',possible?
      (ru?'Для точности 75 % в поколении '+n+' необходимый минимум доступных записей в среднем составляет около '+display+'. Родство записей может повысить этот минимум.':
        'For 75% accuracy in generation '+n+', a necessary lower bound on the mean number of accessible records is about '+display+'. Shared ancestry can raise that minimum.'):
      (ru?'В поколении '+n+' даже совместное чтение не достигает 75 % точности.':'In generation '+n+', even joint decoding cannot reach 75% accuracy.'));
    set('survive',pct(r.s));set('one',pct((1+r.one)/2));
    const known=points.find(a=>a.n===n);
    const low=Math.floor(correct(r.lo)*10)/10,high=Math.ceil(correct(r.hi)*10)/10;
    set('all',known?pct(known.p_correct):Math.abs(r.lo-r.hi)<1.e-10?pct((1+r.lo)/2):fmt(low)+'–'+fmt(high)+'%');
    const g=window.tauAxes('accuracy',[0,100],[50,100],ticks([0,25,50,75,100]),ticks([50,60,70,80,90,100]),'n');
    const upper=rows.map(a=>[a.n,correct(a.hi)]),lower=rows.map(a=>[a.n,correct(a.lo)]);
    g.paint(upper.concat([...lower].reverse()),'#8ce5bd32',0);
    g.paint(upper,mint,1.6);g.paint(lower,mint,1.6);
    g.paint(rows.map(a=>[a.n,correct(a.one)]),pink,2);
    g.marker(n);g.dot(n,correct(r.one),pink);
    for(const a of points)g.dot(a.n,a.p_correct*100,'#fff',2.3);
  }
  function echo(){
    const source=$('drive').value==='source',key=$('band').value.toLowerCase()+'_';
    const series=window.memoryData.feedback.map(row=>[row.day,row[key+(source?'loop':'probe')],row[key+(source?'echo':'passive')]]);
    const scale=source?.24:key==='x_'?1:.4;
    const g=window.tauAxes('echo',[0,60],[0,scale],ticks([0,12,24,36,48,60]),
        [0,.25,.5,.75,1].map(x=>[scale*x,x?fmt(scale*x,2):'0']),ru?'сут':'d',46);
    const diff=series.map(([x,a,b])=>[x,Math.abs(a-b)]);
    set('gap',fmt(Math.max(...diff.map(a=>a[1])),2));set('day',diff.find(a=>a[1]>1e-12)?.[0]??'—');
    for(const [t,x,y] of series){
      if(t>60)break;
      if(x){g.paint([[t,0],[t,x]],mint,6);g.dot(t,x,mint,4);}
      if(y){g.paint([[t,0],[t,y]],violet,2);g.dot(t,y,violet,2.5);}
    }
    set('explain',source?(ru?'Линии совпадают при любой истории общего источника. Показаны первые 60 суток после единичной вспышки.':'The responses coincide for every history of the common source. The plot shows the first 60 days after a unit flash.'):
      key==='x_'?(ru?'В обоих опытах есть исходный импульс. Только в контуре часть сигнала возвращается к X через 24 суток.':'Both models receive the initial pulse. Only the loop returns part of it to X after 24 days.'):
      (ru?'Общий источник выключен. Воздействие только на X вызывает ответ в Y через 12 суток в модели с обратной связью.':'With the common source off, a pulse in X produces a response in Y after 12 days in the feedback model.'));
  }
  function observed(){
    const cut=+$('quality').value,j=+$('cycles').value;
    const visits=window.memoryData.visits.filter(a=>a.cut===cut);
    const r=window.memoryData.cadence.find(a=>a.cut===cut&&a.j===j);
    const g=window.tauAxes('photometry',[-80,3900],[-.22,.23],ticks([0,1200,2400,3600]),
      [-.2,-.1,0,.1,.2].map(a=>[a,fmt(a)]),ru?'сут':'d',45);
    for(const [k,ink,size] of [['W1',mint,4.4],['W2',violet,3]]){
      for(const o of visits)g.dot(o.mjd-(cut?56656.72541574:56656.59362074),visits[0][k]-o[k],ink,size);
    }
    set('countObs',r.n);set('visits',r.visits);set('cycle',r.j);set('overlap',r.overlaps);
    set('minimum',fmt(r.distance,6));
    set('sampling',ru?('Между '+fmt(Math.ceil(r.short*1000)/1000,3)+' и '+fmt(Math.floor(r.long*1000)/1000,3)+' суток нет пар наблюдений. '+
      (r.overlaps?'У нескольких откликов появляются общие участки исходного процесса. Это ещё не доказывает наличие связи.':'В модели с повторами от 0 до '+j+' один общий быстрый источник и два независимых дают одинаковое распределение данных.')):
      ('No pairs of observations are spaced between '+fmt(Math.ceil(r.short*1000)/1000,3)+' and '+fmt(Math.floor(r.long*1000)/1000,3)+' days. '+
      (r.overlaps?'Some echoes now share intervals of the source process. This cannot establish a causal link.':'With terms 0 through '+j+', a shared fast driver and two independent drivers give identical data distributions.')));
    set('colour',ru?'Постоянство цвета при номинальных ошибках. '+fmt(r.color_z,2)+(r.color_z>r.threshold?' > ':' ≤ ')+fmt(r.threshold,2)+
      (cut?'. Отклонить гипотезу этим тестом не удалось.':'. Вывод зависит от качества кадров и исчезает при более строгом отборе.'):
      'Constant colour at nominal errors. '+fmt(r.color_z,2)+(r.color_z>r.threshold?' > ':' ≤ ')+fmt(r.threshold,2)+
      (cut?'. This test does not reject constant colour.':'. The rejection disappears under stricter quality cuts.'));
  }
  $('quality').onchange=$('cycles').oninput=observed;
  addEventListener('resize',observed);observed();
  for(const id of ['arity','open','noise','generation'])$(id).oninput=tree;
  $('drive').onchange=$('band').onchange=echo;
  addEventListener('resize',()=>{tree();echo();});tree();echo();
})();
