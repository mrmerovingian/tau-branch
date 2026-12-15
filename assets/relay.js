(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const records=window.relayData.relay,points=window.relayData['relay-track'];
  const reference=points.filter(p=>p.A===0 && p.kind==='in');
  let row,path,tilt=.18,drag=null,moments;
  const at=(list,time)=>{
    if(time<list[0].t || time>list.at(-1).t)return null;
    let a=0,b=list.length-1;
    while(b-a>1){const k=(a+b)>>1;if(list[k].t<=time)a=k;else b=k;}
    const p=list[a],q=list[b];
    return p.x+(q.x-p.x)*(time-p.t)/(q.t-p.t);
  };
  function scene(time,r,h){
    const canvas=$('journeyPlot'),w=canvas.clientWidth,H=canvas.clientHeight,dpr=devicePixelRatio||1;
    canvas.width=w*dpr;canvas.height=H*dpr;
    const ctx=canvas.getContext('2d');
    ctx.setTransform(dpr,0,0,dpr,0,0);
    const X=w/2,base=H*.78,Y=s=>base-(s-moments[0])/(1.25-moments[0])*H*.67;
    const scale=Math.min(w*.41,H*.6),radius=x=>scale*Math.asinh(x)/Math.asinh(8);
    function line(pts,col,thick=1,dash=[]){
      ctx.beginPath();ctx.setLineDash(dash);ctx.strokeStyle=col;ctx.lineWidth=thick;
      pts.forEach(([a,b])=>ctx.lineTo(a,b));ctx.stroke();
    }
    function ring(t,r,color,width=1,dash=[]){
      const a=radius(r);
      ctx.strokeStyle=color;ctx.lineWidth=width;ctx.setLineDash(dash);ctx.beginPath();
      ctx.ellipse(X,Y(t),a,tilt*a,0,0,2*Math.PI);ctx.stroke();
    }
    function skin(list,t0,t1,N,color,dash=[]){
      const lines=Array.from({length:12},()=>[]);
      for(let i=0;i<=N;i++){
        const t=i===0?t0:i===N?t1:t0+(t1-t0)*i/N,r=at(list,t);
        if(r===null)continue;
        ring(t,r,color+(i===0||i===N?'ac':'50'),.9,dash);
        for(let j=0;j<lines.length;j++){
          const a=j*Math.PI/6;
          lines[j].push([X+Math.cos(a)*radius(r),Y(t)+Math.sin(a)*tilt*radius(r)]);
        }
      }
      lines.forEach((p,i)=>line(p,color+(i%6===0?'da':'45'),i%6===0?1.65:.8,dash));
    }
    const t9=reference.find(p=>p.x===.9).t;
    line([[X,14],[X,H-18]],'#575764',1,[3,5]);
    skin(path,row.origin,1.25,23,purple);
    skin(reference,moments[0],t9,21,green);
    skin(reference,t9,1.25,9,green,[3,4]);
    if(h!==null)ring(time,h,purple,2.3);
    ring(time,r,green,2.8,time>t9?[4,3]:[]);
    const mark=(t,x,c,size)=>{
      ctx.fillStyle=c;ctx.beginPath();ctx.arc(X+radius(x),Y(t),size,0,Math.PI*2);ctx.fill();
    };
    mark(time,r,green,3.3);mark(row.cross,row.xcross,'white',4);
    ctx.font='12px Menlo, monospace';ctx.fillStyle='#d8d8de';
    ctx.fillText('t ↑',9,18);ctx.fillText('x = 8',X-19,H-8);
    ctx.fillStyle=purple;ctx.fillText(t('Горизонт','Horizon'),X+radius(row.final)+8,Y(1.25)+2);
    ctx.fillStyle=green;ctx.fillText(t('Ядро','Core'),X-40,Y(1.25)-10);
    line([[7,Y(time)],[X-radius(Math.max(r,h||0))-7,Y(time)]],'#bcbccc',1,[2,4]);
    ctx.fillStyle='white';ctx.fillText(fmt(time,3),7,Y(time)-6);
  }
  function journey(){
    const j=get('clock'),idx=Math.min(2,Math.floor(j/300)),u=(j-idx*300)/(idx===2?400:300);
    const time=u===1?moments[idx+1]:moments[idx]+u*(moments[idx+1]-moments[idx]);
    const cross=j===600,inner=time>reference.find(p=>p.x===.9).t;
    const r=cross?row.xcross:at(reference,time),h=at(path,time);
    put('clockOut',fmt(time,5));put('ray',(inner?'≈ ':'')+fmt(r,4));put('edge',h===null?'—':fmt(h,4));
    put('stage',j===1000?t('Чтение','Readout'):j===0?t('Пуск','Launch'):j===300?t('Рождение','Formation'):cross?t('Переход','Crossing'):
      j<300?t('До горизонта','Before formation'):j<600?t('Снаружи','Outside'):time>=1.22?t('Расширение','Expansion'):t('Внутри','Inside'));
    document.querySelectorAll('[data-go]').forEach(b=>b.setAttribute('aria-pressed',String(j===[0,300,600,1000][+b.dataset.go])));
    const diagram=$('projection').value==='3d';
    $('journeyPlot').style.cursor=diagram?'ns-resize':'default';
    if(diagram){scene(time,r,h);return;}
    const g=tauAxes('journeyPlot',[-4.1,1.3],[0,8.1],ticks([-4,-3,-2,-1,0,1]),ticks([0,1,2,4,6,8]),'t');
    g.paint(path.map(p=>[p.t,p.x]),purple,2.4);
    for(const below of [false,true])g.paint(reference.filter(p=>below?p.x<=.9:p.x>=.9).map(p=>[p.t,p.x]),green,2.3,below?[4,3]:[]);
    g.marker(time);g.dot(time,r,green);if(h!==null)g.dot(time,h,purple);g.dot(row.cross,row.xcross,'white',4);
  }
  function mass(){
    row=records[get('amp')];path=points.filter(p=>p.A===row.A && p.kind==='horizon');
    moments=[reference[0].t,row.origin,row.cross,1.25];
    const gain=200*row.mass,top=gain?gain*1.15:.7,d=get('amp')===0?2:Math.max(2,Math.ceil(-Math.log10(gain))+1);
    put('gain',fmt(gain,d+1)+' %');put('origin',fmt(row.origin,6));put('crossing',fmt(row.cross,6));
    put('radius',fmt(row.xcross,7));put('finalRadius',fmt(row.final,7));
    const g=tauAxes('massPlot',[0,1],[0,top],ticks([0,.25,.5,.75,1],2),
      ticks([0,top*.25,top*.5,top*.75,top/1.15],d+1),'z',d>4?83:65);
    g.paint(path.slice(-202,-1).map((p,i)=>[i/200,(p.x-1)*100]),purple,2.4);
    g.paint(window.relayData.fractions.map((f,i)=>[i/200,gain*f]),pink,2.3);
    g.marker(.5);g.dot(.5,100*(row.xcross-1),'white',3.7);
    journey();
  }
  function memory(){
    const p=get('kick'),a=Math.exp(.8),slip=u=>4096*(1-a/(Math.hypot(u,a)+u))/(40*u),ok=p>=1250&&p<=1600;
    put('kickOut',p);put('gamma',fmt(Math.hypot(1,p/a),2));put('slip',fmt(slip(p),5));
    put('retained',ok?t('Знак сохранён','Sign retained'):t('Вне оценки','Unresolved'));
    $('retained').style.color=ok?green:pink;
    const g=tauAxes('slipPlot',[900,2100],[.04,.12],ticks([900,1250,1600,2000]),ticks([.04,.06,.08,.10,.12],2),'p',50);
    g.paint([[1250,.04],[1600,.04],[1600,.12],[1250,.12]],green+'20',0);
    for(const y of [1/16,1/12])g.paint([[900,y],[2100,y]],'#94949d',1,[4,3]);
    g.paint(Array.from({length:121},(_,i)=>[900+i*10,slip(900+i*10)]),purple,2.6);
    g.marker(p);g.dot(p,slip(p),ok?green:pink,5);
  }
  let timer=0;
  function stop(){
    cancelAnimationFrame(timer);timer=0;
    put('playMotion',t('▶ Воспроизвести','▶ Play trajectory'));
  }
  $('playMotion').onclick=()=>{
    if(timer){stop();return;}
    if(get('clock')===1000||get('clock')===600)$('clock').value=0;
    const start=performance.now()-get('clock')*12;
    put('playMotion',t('Ⅱ Пауза','Ⅱ Pause'));
    function advance(now){
      $('clock').value=Math.min(1000,Math.max(0,Math.floor((now-start)/12)));
      journey();
      if(get('clock')===1000)stop();else timer=requestAnimationFrame(advance);
    }
    timer=requestAnimationFrame(advance);
  };
  $('clock').addEventListener('input',stop);
  document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();});
  const canvas=$('journeyPlot');
  canvas.onpointerdown=e=>{if($('projection').value==='3d'){drag=[e.clientY,tilt];canvas.setPointerCapture(e.pointerId);}};
  canvas.onpointermove=e=>{if(drag){tilt=Math.max(.045,Math.min(.29,drag[1]+(e.clientY-drag[0])*.003));journey();}};
  canvas.onlostpointercapture=()=>{drag=null;};
  document.querySelectorAll('[data-go]').forEach(b=>b.onclick=()=>{stop();$('clock').value=[0,300,600,1000][+b.dataset.go];journey();});
  for(const [id,f] of [['amp',mass],['clock',journey],['projection',journey],['kick',memory]])$(id).addEventListener('input',f);
  function draw(){mass();memory();}
  addEventListener('resize',draw);draw();
})();
