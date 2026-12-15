(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const rows=window.exteriorData.exterior,rays=window.exteriorData['exterior-rays'];
  function ray(){
    const b=get('scenario'),v=get('tick')/100;
    const subset=rays.filter(p=>p.B===b),line=subset.filter(p=>p.kind==='boundary'),h=subset.filter(p=>p.kind==='horizon');
    const p=line[get('tick')-100],q=h.find(r=>Math.abs(v-r.v)<1e-7);
    const g=tauAxes('rayPlot',[1,5.5],[0,5],ticks([1,2,3,4,5]),ticks([0,1,2,3,4,5]),'ν');
    g.paint([[1,1],[5,5]],'#a0a0aa',1,[5,5]);
    g.paint(line.map(r=>[r.v,r.mu]),pink,1.7);
    g.paint(line.map(r=>[r.v,r.r]),purple,2.5);
    if(h.length){
      g.paint(h.map(r=>[r.v,r.r]),green,2.6);
      g.dot(h[0].v,h[0].r,green,4);
    }
    g.marker(v);g.dot(v,p.r,purple);g.dot(v,p.mu,pink);
    if(q)g.dot(v,q.r,green);
    put('tickOut',fmt(v,2));put('massX',fmt(p.mu,4));put('rayX',fmt(p.r,4));
    put('horizonX',q?fmt(q.r,4):h.length?t('До среза','Before slice'):t('Не установлен','Unresolved'));
    put('rayNote',h.length?t('Горизонт пересекает начальный срез при x ≈ ','The horizon crosses the initial slice at x ≈ ')+fmt(h[0].r,5)+'.':
      t('Луч выходит за конечный радиус 2M. Этого расчёта недостаточно, чтобы установить горизонт.','The ray ends outside the final 2M radius. This test cannot locate a horizon.'));
  }
  function limit(){
    const p=rows[get('massStep')];
    put('massStepOut','× '+fmt(p.ratio,1));put('hitX',p.horizon?fmt(p.horizon,5):t('Вне оценки','Unresolved'));
    put('endB',fmt(p.B,2));put('gapB',fmt(p.gap,5));
    const g=tauAxes('limitPlot',[2.5,4.8],[-2,0.7],ticks([2.5,3,3.5,4,4.5],1),ticks([-2,-1.5,-1,-.5,0,.5],1),'B',43);
    g.paint([[3.0075,0],[4.8,0],[4.8,-2],[3.0075,-2]],green+'18',0);
    g.paint([[2.5,0],[4.8,0]],'#9999a0',1.2);
    g.paint(rows.map(r=>[r.B,r.gap]),purple,2.4);g.dot(3.00745,0,'white',3);
    g.marker(p.B);g.dot(p.B,p.gap,p.horizon?green:pink,5);
  }
  function charge(){
    const sign=get('sign'),g=tauAxes('chargePlot',[0,2.8],[-1.25,1.25],ticks([0,.5,1,1.5,2,2.5],1),ticks([-1,0,1]),'r');
    g.paint([[0,-1.25],[1.852,-1.25],[1.852,1.25],[0,1.25]],green+'18',0);
    g.paint([[0,0],[2.8,0]],'#8c8c98');g.marker(1.852);
    for(const [r,y,c] of [[1.4438,sign,green],[2.1,-sign,purple]]){
      g.paint([[r,0],[r,y]],c,6);g.dot(r,y,c,5);
    }
    put('readSign',sign>0?t('Плюс','Positive'):t('Минус','Negative'));
    put('tolerance',fmt(.0025,4));put('net','0');
  }
  for(const [id,f] of [['scenario',ray],['tick',ray],['massStep',limit],['sign',charge]])$(id).addEventListener('input',f);
  function draw(){ray();limit();charge();}
  addEventListener('resize',draw);draw();
})();
