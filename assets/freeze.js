(() => {
  'use strict';
  const ru=document.documentElement.lang==='ru',t=(r,e)=>ru?r:e;
  const $=id=>document.getElementById(id),val=id=>Number($(id).value),put=(id,x)=>{$(id).textContent=x;};
  const fmt=(s)=>String(s).replace('.',t(',','.')).replace('-','−');
  const dec=(x,k)=>fmt(x.toFixed(k)),sci=x=>fmt(x.toExponential(2));
  const ticks=(a,d=0)=>a.map(x=>[x,dec(x,d)]);
  const table=window.freezeData.freeze,green='#8ce5bd',pink='#ff85c6';
  function measure(){
    const row=table[val('fold')],pos=val('signLate')>0,sign=pos?'> ':'< −',error=val('sensitivity');
    put('floor',sign+dec(.01,2));put('limit',sign+dec(.10,2));
    put('bound',sign+sci(.019/row.scale));put('required',sci(row.sufficient));
    put('fit',10**error<=row.sufficient?t('Выполнено','Met'):t('Без гарантии','No guarantee'));
    put('scale',sci(row.scale));put('span',sci(row.span));
    put('foldOut',dec(row.n,2));put('sensitivityOut',dec(error,2));
    const p=tauAxes('sensitivityPlot',[1,30],[-16.5,-1.5],ticks([1,10,20,30]),ticks([-16,-12,-8,-4,-2]),'n',39);
    p.paint(table.slice(4).map(r=>[r.n,Math.log10(r.sufficient)]),green,2);
    p.paint([[1,error],[30,error]],pink,1.6);p.marker(row.n);
    p.dot(row.n,Math.log10(row.sufficient),green);p.dot(row.n,error,pink,3);
  }
  function reach(){
    const start=val('reply')/1000,xd=.006,xstar=xd-table[0].distance;
    const r=t=>Math.exp(-40*(t-.03))/40,upper=1.03*r(start);
    const available=xd-xstar;
    put('replyOut',dec(start,3));put('reachLimit',sci(upper));
    put('return',upper<available?t('Исключён','Impossible'): .8*r(start)>available?t('Возможен','Possible'):t('Не установлен','Unresolved'));
    const small=$('routeLate').clientWidth<480;
    const p=tauAxes('routeLate',[.048,.26],[.005,.0065],
      ticks(small?[.05,.15,.25]:[.05,.1,.15,.2,.25],2),
      ticks([.005,.0055,.006,.0065],4),'T',59);
    p.paint([[.048,xd],[.26,xd]],'#eeeeef',1.5);
    p.paint([[.048,xstar],[.26,xstar]],'#bd9dfc',1.5);
    p.marker(start);
    const end=xstar+upper;
    if(end<=.0065)p.paint([[start,end],[.26,end]],green,1,[4,4]);
    const path=[];
    for(let j=0;j<=500;j++){
      const T=start+(.26-start)*j/500;
      const x=xstar+1.03*(r(start)-r(T));
      path.push([T,Math.min(x,.0065)]);
      if(x>=.0065)break;
    }
    p.paint(path,green,2);p.dot(start,xstar,green);
  }
  $('signLate').onchange=measure;$('fold').oninput=measure;$('sensitivity').oninput=measure;
  $('reply').oninput=reach;window.addEventListener('resize',()=>{measure();reach();});
  measure();reach();
})();
