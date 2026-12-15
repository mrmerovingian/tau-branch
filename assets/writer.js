(() => {
  'use strict';
  const get=id=>document.getElementById(id);
  const put=(id,s)=>{get(id).textContent=s;};
  const t=(ru,en)=>document.documentElement.lang==='ru'?ru:en;
  const fmt=(n,d=4)=>n.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const data=window.writerData,ray=data['writer-ray'];
  // Label 28 is the background generator through the readout event.
  const r=data.writer[28], crossing=1-r.crossT/r.t;
  const violet='#bd9cff',green='#8ce5bd',pink='#ff88bf',pale='#c5c5ce';
  put('outside35',fmt(r.outside,5));put('mass35',fmt(r.B,5));
  const flight=get('flight35'),epoch=get('epoch35');
  let exact=false;
  function ports(){
    const f=exact?crossing:Number(flight.value)/1000;
    put('clockOut35',fmt(f*100,1)+' %');
    put('seen35',exact?t('На горизонте','At horizon'):
      f<crossing?t('Виден','Visible'):t('За горизонтом','Inside horizon'));
    const canvas=get('causal35'),w=canvas.clientWidth,h=canvas.clientHeight;
    const dpr=window.devicePixelRatio||1;
    canvas.width=Math.round(dpr*w);canvas.height=Math.round(dpr*h);
    const c=canvas.getContext('2d');
    c.scale(dpr,dpr);
    const X=x=>19+(w-38)*(x-r.xl)/(r.xr-r.xl);
    const Y=s=>h-43-s*(h-87);
    const line=(a,b,col,lw=1,dash=[])=>{
      c.strokeStyle=col;c.lineWidth=lw;c.setLineDash(dash);
      c.beginPath();c.moveTo(...a);c.lineTo(...b);c.stroke();
    };
    const text=(x,y,s,col=pale,align='center')=>{
      c.fillStyle=col;c.textAlign=align;
      c.font=(w<390?'11':'13')+'px ui-monospace,monospace';
      c.fillText(s,x,y);
    };
    const dot=(x,y,color,size)=>{
      c.beginPath();c.arc(x,y,size,0,2*Math.PI);
      c.fillStyle=color;c.fill();c.setLineDash([]);c.lineWidth=1.6;c.strokeStyle='#08080a';c.stroke();
    };
    const horiz=s=>X(r.xh-(1-s)*r.t);
    const start=[X(r.x),Y(0)];
    for(let i=0;i<5;i++){
      const y=Y(i/4);
      line([X(r.xl),y],[X(r.xr),y],i===4?'#8e8e96':'#28282c',1);
    }
    c.fillStyle='rgba(255,130,193,.05)';
    c.beginPath();c.moveTo(X(r.xl),Y(0));c.lineTo(horiz(0),Y(0));c.lineTo(horiz(1),Y(1));c.lineTo(X(r.xl),Y(1));c.fill();
    line([horiz(0),Y(0)],[horiz(1),Y(1)],pink,1.6,[5,5]);
    line([X(r.xl),Y(f)],[X(r.xr),Y(f)],'#888891',1,[2,4]);
    for(const [dx,col] of [[-1,violet],[1,green]]){
      const point=[X(r.x+dx*r.t*f),Y(f)];
      line(start,[X(r.x+dx*r.t),Y(1)],col+'72',1.6);
      line(start,point,col,2.6);
      dot(...point,col,5);
    }
    dot(...start,'#fff',4);
    if(exact)dot(horiz(crossing),Y(crossing),pink,6);
    text(13,Y(1)-13,t('В шар','Inward'),violet,'left');
    text(w-11,Y(1)-13,t('Наружу','Outward'),green,'right');
    text(Math.min(horiz(1),w-106),Y(1)-13,t('Горизонт','Horizon'),pink);
    text(horiz(0)-11,Y(0)+19,t('Скрыто','Hidden'),pink);
    text(start[0],Y(0)+19,t('Запись','Record'),'#fff');
    text(w-11,Y(0)+19,t('Видно','Visible'),green,'right');
    text(4,Y(1)+5,'Σ',pale,'left');
    text(3,Y(0)+5,'Σ′',pale,'left');
  }
  function signal(){
    const n=Number(epoch.value),p=ray[n];
    put('epochOut35',fmt(p.eta,5));
    put('state35',p.plus<0?t('Захвачена','Trapped'):p.minus>0?t('Антизахвачена','Anti-trapped'):t('Обычная','Untrapped'));
    put('minus35',fmt(p.minus));put('plus35',fmt(p.plus));put('radius35',fmt(p.R));
    const ticks=(a,d)=>a.map(v=>[v,fmt(v,d)]);
    const g=tauAxes('sign35',[-.2,.8],[-1.65,3.1],ticks([-.2,0,.2,.4,.6,.8],1),ticks([-1,0,1,2,3],0),'η',33);
    g.paint([[-.2,0],[.8,0]],'#dedee2',1);
    g.marker(p.eta);
    for(const [key,col] of [['minus',violet],['plus',green]]){
      g.paint(ray.map(v=>[v.eta,v[key]]),col,1.7);
      g.dot(p.eta,p[key],col,4.4);
    }
    document.querySelectorAll('[data-epoch]').forEach(b=>b.setAttribute('aria-pressed',String(+b.dataset.epoch===n)));
  }
  for(const [id,f] of [['send35',0],['cross35',crossing],['arrive35',1]]){
    get(id).addEventListener('click',()=>{flight.value=Math.round(1000*f);exact=f===crossing;ports();});
  }
  document.querySelectorAll('[data-epoch]').forEach(b=>b.addEventListener('click',()=>{epoch.value=b.dataset.epoch;signal();}));
  flight.addEventListener('input',()=>{exact=false;ports();});
  epoch.addEventListener('input',signal);
  addEventListener('resize',()=>{ports();signal();});
  ports();signal();
})();
