(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const data=window.precursorData,core=1.13-1/512;
  // A 3D projection of a comoving domain of dependence. The actual
  // areal radius is not plotted. The missing part past s* is unfilled.
  function cone(star){
    const el=$('cap33'),w=el.clientWidth,h=el.clientHeight,dpr=devicePixelRatio||1;
    el.width=Math.round(w*dpr);el.height=Math.round(h*dpr);
    const c=el.getContext('2d');
    c.setTransform(dpr,0,0,dpr,0,0);
    const length=w*.744,origin=w*.176,rad=Math.min(.37*h,.29*w),cy=h*.48;
    const X=s=>origin+s*length/core;
    const cut=star!==null&&star<core,end=cut?star:core;
    const vertex=(s,u)=>[X(s)+rad*(1-s/core)*.39*Math.cos(u),cy+rad*(1-s/core)*Math.sin(u)];
    function edge(a,b,col,dash=[]){
      c.beginPath();c.setLineDash(dash);c.strokeStyle=col;c.lineWidth=1;
      c.moveTo(...a);c.lineTo(...b);c.stroke();
    }
    function ring(s,color,width){
      const r=rad*(1-s/core);
      c.setLineDash([]);c.lineWidth=width;c.strokeStyle=color;c.beginPath();
      c.ellipse(X(s),cy,.39*r,r,0,0,Math.PI*2);c.stroke();
    }
    for(let i=0;i<16;i++){
      const u=i*Math.PI/8;
      edge(vertex(0,u),vertex(end,u),i%4?'#33333e':'#82828e');
      if(cut&&i%4===0)edge(vertex(end,u),vertex(core,u),'#52525f',[3,5]);
    }
    for(let i=1;i<30&&core*i/30<end;i++)ring(core*i/30,'#9985ce',.9);
    ring(0,'#f2f2f4',1.5);
    edge([origin,cy],[X(end),cy],green,[3,4]);
    if(cut){
      ring(end,pink,2.2);c.fillStyle='#ff85c631';c.fill();
      edge([X(end),cy],[X(end),h-26],pink,[3,4]);
    }
    c.fillStyle='#dadade';c.textAlign='center';c.font='12px Menlo,monospace';
    c.fillText('s = 0',origin,h-7);
    c.fillStyle=cut?pink:green;
    c.fillText(cut?'s∗ = '+fmt(star,3):'b = '+fmt(core,3),Math.min(w-47,X(end)),h-7);
  }
  function stage(star){
    if(star!==null&&star<core)return t('Сингулярность','Singular centre');
    if(star!==null&&star<=1.2)return t('Влияет запись','Sensitive to the bit');
    return t('Регулярный участок','Regular patch');
  }
  function history(){
    const p=data.precursor[get('beta33')],bang=p.star;
    put('beta33Out',fmt(p.beta,3));put('outcome33',stage(bang));
    put('time33',bang===null?t('Нет','None'):fmt(bang,5));put('margin33',bang===null?'—':fmt(core-bang,5));
    put('minimum33',fmt(p.minimum,5));
    cone(bang);
    const g=tauAxes('cubic33',[0,1],[-.44,1.1],ticks([0,.25,.5,.75,1],2),ticks([-.4,0,.4,.8,1],1),'x',46);
    const pts=Array.from({length:251},(_,i)=>{const x=i/250;return [x,p.lam-x+p.q*x**3];});
    g.paint([[0,0],[1,0]],'#cacacc',1.2,[5,3]);g.paint(pts,purple,2);
    g.dot(p.xm,p.minimum,p.minimum<0?pink:green);g.dot(1,p.lam-1+p.q,'white',3);
  }
  function delay(){
    const p=data.past[get('delay33')];
    put('delay33Out',fmt(p.u,3));put('verdict33',stage(p.star));put('step33',fmt(p.D,6));put('star33',fmt(p.star,6));put('reserve33',fmt(p.margin,6));
    const g=tauAxes('delayPlot33',[0,.3],[.86,1.36],ticks([0,.1,.2,.3],1),ticks([.9,1,1.128,1.2,1.3],3),'u',56);
    g.paint([[0,core],[.3,core],[.3,1.2],[0,1.2]],'rgba(182,154,250,.22)',0);
    g.paint(data.past.map(k=>[k.u,k.star]),green,2);g.marker(p.u);g.dot(p.u,p.star,p.star<core?pink:green);
  }
  const list=m=>data.access.filter(r=>r.mode===m);
  function exterior(){
    const mode=$('slice33').value,rows=list(mode),p=rows[get('mass33')];
    const i=rows.findIndex(x=>x.gap<=0),l=rows[i-1],r=rows[i];
    const critical=l.B+l.gap*(r.B-l.B)/(l.gap-r.gap);
    put('mass33Out',fmt(p.B,3));put('front33',fmt(p.y55,5));put('gap33',fmt(p.gap,5));put('limit33','≈ '+fmt(critical,3));
    put('visible33',p.gap<=0?t('Отправитель скрыт','Sender hidden'):t('Нужен расчёт слоя','Layer unresolved'));
    const g=tauAxes('access33',[0,4.8],[-3,3.2],ticks([0,1,2,3,4,4.8],1),ticks([-3,-2,-1,0,1,2,3]),'B');
    for(const m of ['early','late'])g.paint(list(m).map(k=>[k.B,k.gap]),'#80808e',1.2,[4,3]);
    g.paint([[0,0],[4.8,0]],'white',1);
    g.paint(rows.map(k=>[k.B,k.gap]),purple,2);g.dot(critical,0,'white',3);g.marker(p.B);g.dot(p.B,p.gap,p.gap<=0?pink:green);
  }
  for(const [id,fn] of [['beta33',history],['delay33',delay],['mass33',exterior]])$(id).addEventListener('input',fn);
  $('slice33').addEventListener('change',exterior);
  function render(){history();delay();exterior();}
  addEventListener('resize',render);render();
})();
