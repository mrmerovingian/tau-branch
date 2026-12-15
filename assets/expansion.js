(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const rows=window.expansionData.expansion;
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';
  function early(){
    const i=get('stage'),p=rows[i],first=rows.slice(0,833);
    put('stageOut',fmt(p.t,5));put('scale',fmt(p.a,5));put('rate',fmt(p.H,4));
    put('round',fmt(p.HR,4));put('sound',fmt(Math.sqrt(p.cs2),3));
    const g=tauAxes('evolvePlot',[.08,.33],[-2.5,2.2],ticks([.1,.2,.3],1),ticks([-2,-1,0,1,2]),'t');
    g.paint([[.08,0],[.33,0]],'#73737c');
    g.paint(first.slice(0,737).map(q=>[q.t,q.H]),purple,2.4);
    g.paint(first.slice(736).map(q=>[q.t,q.H]),green,2.4);
    g.marker(p.t);g.dot(p.t,p.H,'white',4);
    document.querySelectorAll('[data-phase]').forEach(b=>b.setAttribute('aria-pressed',Number(b.dataset.phase)===i));
  }
  function future(){
    const p=rows[get('meeting')],d=rows[1344].eta,limit=rows[0].remaining;
    const possible=2*p.remaining>d;
    put('meetingOut',fmt(p.eta,4));put('common',possible?t('Встреча возможна','Can meet'):t('Встреча исключена','Cannot meet'));
    $('common').style.color=possible?green:pink;
    put('distance',fmt(d,4));put('reach',fmt(2*p.remaining,4));put('receiveEta',fmt(d,4));
    const g=tauAxes('coneDiagram',[0,limit],[0,2],[[0,'0'],[.5,fmt(.5,1)],[limit,'∞']],ticks([0,.5,1,1.5,2],1),'η');
    function cone(y,color){
      const x=p.eta,dist=p.remaining;
      const vertices=[[x,y],[Math.min(limit,x+2-y),Math.min(2,y+dist)],[limit,Math.min(2,y+dist)],
        [limit,Math.max(0,y-dist)],[Math.min(limit,x+y),Math.max(0,y-dist)],[x,y]];
      g.paint(vertices,color+'33',0);g.paint(vertices,color,1.5);
      g.paint([[0,y],[limit,y]],color,1,[3,5]);g.dot(x,y,color,4);
    }
    cone(.5+d,purple);cone(.5,green);
    g.paint([[0,.5+d],[d,.5]],'#fff',2);
    g.dot(0,.5+d,'white',3);g.dot(d,.5,'white',3);g.marker(p.eta);
  }
  function coast(){
    const p=get('momentum'),gamma=u=>Math.hypot(1,u/5),L=u=>u/(25*(gamma(u)+1));
    const lo=u=>.5-L(u),hi=u=>.5-L(u)/1.0001;
    const admitted=lo(p)>.319 && hi(p)<.320;
    put('momentumOut',fmt(p,1));put('initialSpeed',fmt(p/(5*gamma(p)),5));put('cost',fmt(gamma(p)-1,4));
    put('limitR','≈ '+fmt((lo(p)+hi(p))/2,5));
    put('retention',admitted?t('Есть оценка','Bound applies'):t('Вне оценки','Inconclusive'));
    $('retention').style.color=admitted?green:purple;
    const g=tauAxes('coastPlot',[40,60],[.315,.3245],ticks([40,45,50,55,60]),ticks([.316,.318,.320,.322,.324],3),'P',54);
    g.paint([[40,.319],[60,.319],[60,.320],[40,.320]],green+'40',0);
    const xs=Array.from({length:201},(_,i)=>40+i/10);
    for(const fun of [lo,hi])g.paint(xs.map(x=>[x,fun(x)]),purple,1.6);
    g.marker(p);g.dot(p,lo(p),admitted?green:'white',4);
  }
  for(const b of document.querySelectorAll('[data-phase]'))b.addEventListener('click',()=>{
    $('stage').value=b.dataset.phase;early();
  });
  for(const [id,f] of [['meeting',future],['stage',early],['momentum',coast]])$(id).addEventListener('input',f);
  function draw(){early();future();coast();}
  addEventListener('resize',draw);draw();
})();
