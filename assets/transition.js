(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const data=window.transitionData,flight=data['transition-boost'];
  const xi0=Math.PI/2+.8-7/(32*512),end=xi0-1.55;
  const track=data.transition.slice(270,1046).map(q=>{
    const x=xi0-q.eta-.70,m=q.H*Math.sin(x),g=q.r*Math.cos(x);
    return {...q,x,R:Math.sin(x)/q.r,inward:m-g,outward:m+g};
  });
  const white='#f2f2f4',shell=$('shell'),pi=Math.PI;
  shell.tabIndex=0;
  let tilt=.45,rot=-.32,drag=null;
  function globe(x){
    const box=shell.getBoundingClientRect(),w=box.width,h=box.height,dpr=devicePixelRatio||1;
    shell.width=Math.round(w*dpr);shell.height=Math.round(h*dpr);
    const c=shell.getContext('2d'),size=Math.min(h*.435,w*.375);
    c.setTransform(dpr,0,0,dpr,0,0);c.translate(w*.5,h*.5);
    // Orthographic view of a great S², with the polar axis along local x.
    function pos(u,v){
      const a=Math.cos(u),b=Math.sin(u)*Math.cos(v),z=Math.sin(u)*Math.sin(v);
      const p=a*Math.cos(tilt)-z*Math.sin(tilt),depth=a*Math.sin(tilt)+z*Math.cos(tilt);
      return [size*(p*Math.cos(rot)-b*Math.sin(rot)),size*(p*Math.sin(rot)+b*Math.cos(rot)),depth];
    }
    function curve(fn,col,weight,faint=.18){
      const list=Array.from({length:151},(_,i)=>fn(i/150));
      c.lineWidth=weight;c.strokeStyle=col;
      for(const front of [false,true]){
        c.beginPath();c.globalAlpha=front?1:faint;
        for(const [a,b,d] of list)if((d>0)===front)c.lineTo(a,b);else c.moveTo(a,b);
        c.stroke();
      }
      c.globalAlpha=1;
    }
    c.strokeStyle='#73737b';c.beginPath();c.arc(0,0,size,0,2*pi);c.stroke();
    const ring=(u,col,weight,b)=>curve(v=>pos(u,2*pi*v),col,weight,b);
    for(let i=1;i<12;i++)ring(pi*i/12,'#424249',.85);
    for(let i=0;i<20;i++)curve(u=>pos(pi*u,i*pi/10),'#424249',.85);
    for(const [u,col] of [[xi0,pink],[end,purple]])ring(u,col,1.25,.36);
    curve(v=>pos(xi0+(x-xi0)*v,pi/2),white,2.5,.55);
    ring(x,green,2.55,.36);
    for(const [u,col] of [[xi0,pink],[end,purple],[x,green]]){
      const [a,b]=pos(u,pi/2);
      c.fillStyle=col;c.beginPath();c.arc(a,b,col===green?5:3,0,2*pi);c.fill();
    }
    c.font='12px Menlo,monospace';
    c.fillStyle=pink;c.fillText(t('Запись','Source'),-w*.5+3,-h*.5+15);
    c.fillStyle=purple;c.textAlign='right';c.fillText(t('Приём','Readout'),w*.5-3,h*.5-7);
  }
  const current=()=>track[get('slice')+350];
  function ray(){
    const q=current(),a=q.inward,b=q.outward;
    const matches=[-350,-225,0,225,425].includes(get('slice'));
    $('stage').value=matches?String(get('slice')):'custom';
    put('sliceOut',fmt(q.eta,3));
    put('scale',fmt(1/q.r,4));put('radius',fmt(q.R,4));put('hubble',fmt(q.H,4));
    put('sound',fmt(q.cs2,5));put('inward',fmt(a,5));put('outward',fmt(b,5));
    put('region',a*b<0?t('Обычная','Untrapped'):a*b===0?t('Предельная','Marginal'):
      a<0?t('Захваченная','Trapped'):t('Расширяющаяся','Anti-trapped'));
    const ax=tauAxes('fronts',[-.7,.85],[-1.2,1.3],ticks([-.6,-.3,0,.3,.6],1),ticks([-1,0,1]),'η');
    ax.paint([[-.7,0],[.85,0]],'#a0a0a9',1);
    ax.marker(q.eta);
    for(const [key,col] of [['inward',green],['outward',pink]]){
      ax.paint(track.map(p=>[p.eta,p[key]]),col,1.8);ax.dot(q.eta,q[key],col);
    }
    globe(q.x);
  }
  function ride(){
    const r=flight[get('clock')];
    put('clockOut','x = '+fmt(r.decades,2));put('impulse',fmt(r.p,2));
    put('gamma',fmt(r.gamma,4));put('betaValue',fmt(1-r.gap,9));
    put('left',r.remaining.toExponential(3).replace('.',t(',','.')).replace('e-','e−'));
    put('slip',fmt(r.slip,6));
    const ax=tauAxes('boost',[0,8.15],[0,3.6],ticks([0,2,4,6,8]),
      [[0,'1'],[1,'10'],[2,'100'],[3,'1000']],'x',48);
    ax.paint(flight.map(q=>[q.decades,Math.log10(q.gamma)]),purple,2);
    ax.marker(r.decades);ax.dot(r.decades,Math.log10(r.gamma),green);
  }
  function waiting(){
    const points=data['transition-station'],j=get('waitTime'),s=points[j],h=1+j/10;
    put('waitTimeOut',fmt(h,1));
    put('margin',fmt(s.margin*1e9,3)+' × 10⁻⁹');
    put('lateEta',fmt(s.eta,7));put('lateWidth',fmt(s.width_start,6));put('lateScale',fmt(s.a,2));
    const axis=tauAxes('windowPlot',[1,10],[-.25,1.10],ticks([1,3,5,7,9,10]),ticks([-.25,0,.5,1],2),'',54);
    const lower=points.map((q,i)=>[1+i/10,1-512*(q.xhi-q.xlo)]);
    axis.paint([[1,1],...lower,[1,1]],'rgba(140,229,189,.17)',0);
    axis.paint(lower,green,1.8);axis.paint([[1,1],[10,1]],green,1.8);
    axis.marker(h);axis.dot(h,1,purple);axis.dot(h,lower[j][1],purple);
  }
  $('waitTime').addEventListener('input',waiting);
  put('anec',fmt(data['transition-ends'][0].ANEC,7));
  const option=new Option(t('Промежуточный момент','Intermediate time'),'custom');
  option.disabled=true;$('stage').add(option);
  $('stage').addEventListener('change',()=>{$('slice').value=$('stage').value;ray()});
  $('slice').addEventListener('input',ray);$('clock').addEventListener('input',ride);
  shell.addEventListener('pointerdown',e=>{
    shell.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,tilt,rot];
  });
  shell.addEventListener('pointermove',e=>{
    if(!drag)return;
    tilt=drag[2]+(e.clientX-drag[0])*.012;rot=drag[3]+(e.clientY-drag[1])*.012;globe(current().x);
  });
  shell.addEventListener('lostpointercapture',()=>{drag=null;});
  shell.addEventListener('keydown',e=>{
    if(e.key==='Home'){tilt=.45;rot=-.32;}
    else if(e.key==='ArrowLeft'||e.key==='ArrowRight')tilt+=e.key==='ArrowLeft'?-.1:.1;
    else if(e.key==='ArrowUp'||e.key==='ArrowDown')rot+=e.key==='ArrowUp'?-.1:.1;
    else return;
    e.preventDefault();globe(current().x);
  });
  function draw(){ray();ride();waiting();}
  addEventListener('resize',draw);draw();
})();
