(() => {
  'use strict';
  const $=id=>document.getElementById(id), t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const put=(id,s)=>{$(id).textContent=s;};
  const fmt=x=>String(x).replace('.',t(',','.')).replace('-','−');
  const ticks=a=>a.map(v=>[v,fmt(v)]);
  const stages=t(['Вакуум','Слой','Пыль','Остановка','Разгон','Ядро'],
                 ['Vacuum','Layer','Dust','Stop','Onset','Core']);
  const green='#8ce5bd',pink='#ff85c6';
  function render(){
    const r=window.balanceData.balance.find(x=>x.tag===Number($('path').value));
    const n=Number($('part').value);
    const flux=[0,r.layer,r.dust,r.stop,r.rise,0];
    const cost=[r.exterior_cost,r.layer_cost,r.dust_cost,r.stop_cost,r.rise_cost,r.tail_cost];
    put('total',fmt(r.flux.toFixed(5)));
    put('partOut',n+' · '+stages[n-1]);put('stepB',fmt(flux[n-1].toFixed(5)));
    put('ri',fmt(r.r_i.toFixed(5)));put('endX',fmt(r.x_inf.toFixed(6)));
    put('deltaB',fmt(r.residual.toExponential(2)));
    const a=tauAxes('costPlot',[0,6],[-56,5],ticks([0,1,2,3,4,5,6]),ticks([-50,-40,-30,-20,-10,0]),'');
    a.marker(n);
    function series(steps,scale,colour){
      const points=[[0,0]];
      steps.forEach((v,i)=>points.push([i+1,points[i][1]+scale*v]));
      a.paint(points,colour,2);
      points.forEach(([x,y])=>a.dot(x,y,colour,x===n?5:2.5));
    }
    series(cost,-1,pink);series(flux,1,green);
  }
  function verdict(){
    const m=Number($('massFactor').value);
    put('massFactorOut',m+' ×');
    put('verdict',m<=100?t('Исключено','Excluded'):t('Не решено','Unresolved'));
  }
  for(const id of ['part','path'])$(id).addEventListener('input',render);
  $('massFactor').addEventListener('input',verdict);
  addEventListener('resize',render);render();verdict();
})();
