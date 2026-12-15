(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const d=window.parentData,track=d.parent,layer=d['parent-layer'],tube=$('worldtube');
  const start=d['parent-station'],axis=d['parent-axis'],pulse=d['parent-pulse'];
  const sphere=(m,p)=>m*p<0?t('Обычная','Untrapped'):m*p===0?t('Предельная','Marginal'):
    m>0?t('Антизахваченная','Anti-trapped'):t('Захваченная','Trapped');
  // Orthographic projection of circular sections. The time axis is tilted
  // by a fixed angle towards the viewer. Use a common scale for both laws.
  function drawTube(i,suffix){
    const w=tube.clientWidth,h=tube.clientHeight,dpr=devicePixelRatio||1;
    tube.width=Math.round(w*dpr);tube.height=Math.round(h*dpr);
    const c=tube.getContext('2d'),tilt=.36,scale=Math.min(h*.138,w*.147);
    c.setTransform(dpr,0,0,dpr,0,0);c.lineWidth=1;
    const X=j=>w*.08+w*.73*j/900;
    function pos(j,u){
      const r=track[j]['R'+suffix]*scale;
      return [X(j)+r*tilt*Math.cos(u),h*.5+r*Math.sqrt(1-tilt**2)*Math.sin(u)];
    }
    function ring(j,color,width=1){
      c.strokeStyle=color;c.lineWidth=width;
      c.beginPath();for(let k=0;k<=128;k++)c.lineTo(...pos(j,Math.PI*k/64));c.stroke();
    }
    c.setLineDash([3,6]);c.strokeStyle='#686872';c.beginPath();c.moveTo(0,h/2);c.lineTo(w,h/2);c.stroke();c.setLineDash([]);
    for(let k=0;k<16;k++){
      c.strokeStyle=k%8===4?'#93939c':'#35353b';c.beginPath();
      for(let j=0;j<=900;j+=3)c.lineTo(...pos(j,k*Math.PI/8));
      c.stroke();
    }
    for(let j=0;j<=900;j+=25){
      const m=track[j]['minus'+suffix],p=track[j]['plus'+suffix];
      ring(j,m*p<0?'#74747c':m<0?pink:green);
    }
    ring(i,'#fff',2.5);
    c.fillStyle='#fff';c.beginPath();c.arc(X(i),h/2,3.5,0,Math.PI*2);c.fill();
    c.fillStyle='#bdbdc6';c.font='12px Menlo,monospace';c.textAlign='left';
    c.fillText('η = '+fmt(-.2,2),2,h-7);c.textAlign='right';c.fillText(fmt(.7,2),w-2,h-7);
  }
  function path(){
    const s=$('law').value==='mix'?'':'0',i=get('instant')+200,q=track[i],m='minus'+s,p='plus'+s;
    put('instantOut',fmt(q.eta,3));put('statusRay',sphere(q[m],q[p]));put('factor',fmt(1/q['r'+s],4));
    put('areaR',fmt(q['R'+s],4));put('rateH',fmt(q['H'+s],4));put('rateIn',fmt(q[m],5));put('rateOut',fmt(q[p],5));
    put('cost',fmt(-2*(track[650][m]-track[100][m]),5));
    drawTube(i,s);
    const a=tauAxes('signPlot',[-.2,.7],[-1.65,3],ticks([-.2,0,.2,.4,.6],1),ticks([-1,0,1,2,3]),'η');
    a.paint([[-.2,0],[.7,0]],'#8e8e95');a.marker(q.eta);
    for(const [key,col] of [[m,green],[p,pink]]){
      a.paint(track.map(k=>[k.eta,k[key]]),col,1.8);a.dot(q.eta,q[key],col);
    }
  }
  function skin(){
    const r=layer[get('edge')];
    put('edgeOut',fmt(r.ratio,4));put('compact',fmt(r.compact,6));
    put('rb32',fmt(layer[0].R,5));put('mass2',fmt(r.mass2,5));put('rho32',fmt(r.rho,5));
    const a=tauAxes('mass32',[1,1.02],[.89,1.01],ticks([1,1.01,1.02],2),ticks([.9,.95,1],2),'',53);
    a.paint([[1,1],[1.02,1]],pink,1.25,[4,3]);a.paint(layer.map(v=>[v.ratio,v.compact]),green,2);
    a.marker(r.ratio);a.dot(r.ratio,r.compact,green);
  }
  function late(){
    const j=get('read32'),r=start[j],x=1+j/100;
    put('read32Out',fmt(x,2));put('tol32',fmt(r.margin*1.e9,3)+' × 10⁻⁹');
    put('readEta',fmt(r.eta,7));put('startL',fmt(r.lo,7));put('startH',fmt(r.hi,7));
    const a=tauAxes('starts32',[1,2],[.15478,.15508],ticks([1,1.25,1.5,1.75,2],2),ticks([.1548,.1549,.155,.15505],5),'',76);
    const pts=start.map((p,i)=>[1+i/100,p.lo]);
    a.paint([[1,r.hi],...pts,[1,r.hi]],'rgba(141,232,189,.16)',0);
    a.paint(pts,green,1.8);a.paint([[1,r.hi],[2,r.hi]],green,1.8);
    a.marker(x);a.dot(x,r.hi,purple);a.dot(x,r.lo,purple);
  }
  function travel(){
    const j=get('cross32'),q=axis[j];
    put('cross32Out',fmt(q.eta,3));put('axisMode',j<650?t('До центра','Ingoing'):j===650?t('В центре','At centre'):t('После центра','Outgoing'));
    put('radius32',fmt(q.R,4));put('scale32',fmt(q.a,4));
    put('state32',j===650?'—':sphere(q.minus,q.plus));
    const a=tauAxes('axisR',[0,2.12],[0,1.05],ticks([0,.5,1,1.5,2],1),ticks([0,.5,1],1),'η');
    a.paint(axis.slice(0,651).map(x=>[x.eta,x.R]),pink,1.9);
    a.paint(axis.slice(650).map(x=>[x.eta,x.R]),green,1.9);
    a.marker(q.eta);a.dot(q.eta,q.R,'#fff');
  }
  function wave(){
    const a=tauAxes('shape32',[-1.5,4.5],[-.75,.75],ticks([-1,0,1,2,3,4]),ticks([-.6,0,.6],1),'p',45);
    const pts=k=>pulse.map(q=>[q.phase,q[k]]);
    a.paint([...pts('lo'),...pts('hi').reverse()],'rgba(181,147,255,.46)',0);
    a.paint(pts('free'),green,1.8);
    for(const r of [pulse[200],pulse[500]]){a.marker(r.phase);a.dot(r.phase,r.free,pink);}
  }
  $('law').addEventListener('change',path);
  for(const [id,fn] of [['instant',path],['edge',skin],['read32',late],['cross32',travel]])$(id).addEventListener('input',fn);
  function draw(){path();skin();late();travel();wave();}
  addEventListener('resize',draw);draw();
})();
