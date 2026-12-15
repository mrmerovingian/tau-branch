(() => {
  'use strict';
  const el=id=>document.getElementById(id);
  const val=id=>el(id).value;
  const put=(id,s)=>{el(id).textContent=s;};
  const t=(ru,en)=>document.documentElement.lang==='ru'?ru:en;
  const fmt=(x,d=2)=>Number(x).toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(v,d=0)=>v.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',violet='#bd9cff',pink='#ff88bf',white='#efeff2';
  function listen(fn,...ids){
    ids.forEach(id=>el(id).addEventListener(el(id).tagName==='SELECT'?'change':'input',fn));
    addEventListener('resize',fn);fn();
  }
  const report=(id,x,nums,caption)=>{
    put(id+'Value',x);put(id+'Note',caption);
    nums.forEach((n,i)=>put(id+'N'+i,n));
  };
  const span=(a,b,n,d=1)=>ticks(Array.from({length:n+1},(_,i)=>a+i*(b-a)/n),d);
  const pc=(x,d=1)=>fmt(100*x,d)+' %';
  const hline=(g,a,b,y,c=white)=>g.paint([[a,y],[b,y]],c,1,[4,4]);

  const line=(g,rows,x,y,col,w=2)=>g.paint(rows.map(r=>[x(r),y(r)]),col,w);


  const d=window.blendsData,chosen=()=>val('object46'),band=()=>val('filter46');
  const rows=key=>d['peers-image'+key].filter(v=>v.id===chosen()&&v.band===band());
  const target=i=>i==='1716222'?'J0209':'25819';
  const flux=(x,q=1)=>fmt(Math.abs(x)<5e-9?0:x,q)+t(' мкЯн',' µJy');
  const arc=x=>fmt(x,2)+'″';
  const name=()=>target(chosen())+' · '+band()+'  ';
  const ts=(rows,fun)=>rows.map(fun);
  function map(){
    const id='image46',v=rows('')[0],key=val('map46'),data=rows('-grid');
    const node=el(id+'Plot'),w=node.clientWidth,h=node.clientHeight,ratio=window.devicePixelRatio||1;
    node.width=w*ratio;node.height=h*ratio;
    const c=node.getContext('2d');
    c.setTransform(ratio,0,0,ratio,0,0);
    const side=Math.floor(Math.min(w-6,h-45)),step=side/25,x=w/2,y=side/2+2;
    const X=i=>x-i*step,Y=j=>y-j*step;
    const top=Math.max(...data.map(r=>key==='diff'?Math.abs(r.diff):Math.max(Math.abs(r.before),Math.abs(r.after))));
    const color=f=>{
      const u=Math.sqrt(Math.min(1,Math.abs(f))),rgb=f<0?[255,100,160]:[114,255,191];
      return 'rgb('+rgb.map(a=>Math.round(12+(a-12)*u)).join(',')+')';
    };
    for(const r of data){
      c.fillStyle=color(r[key]/top);
      c.fillRect(Math.round(X(r.x+.5)),Math.round(Y(r.y+.5)),Math.round(X(r.x-.5))-Math.round(X(r.x+.5)),Math.round(Y(r.y-.5))-Math.round(Y(r.y+.5)));
    }
    function stroke(col){
      c.lineWidth=3;c.strokeStyle='#050509';c.stroke();c.lineWidth=1.4;c.strokeStyle=col;c.stroke();
    }
    for(const r of rows('-fit'))if(r.k){
      c.beginPath();c.arc(X(r.x),Y(r.y),step*.75,0,Math.PI*2);stroke(white);
    }
    const size=step*.72;
    c.beginPath();c.moveTo(x-size,y);c.lineTo(x+size,y);c.moveTo(x,y-size);c.lineTo(x,y+size);stroke(white);
    if(key==='diff'){
      const a=X(v.peak_x),b=Y(v.peak_y),r=.6*step;
      c.beginPath();c.moveTo(a,b-r);c.lineTo(a+r,b);c.lineTo(a,b+r);c.lineTo(a-r,b);c.closePath();stroke(violet);
    }
    c.font='12px Menlo,monospace';c.fillStyle=white;c.textAlign='left';
    const left=x-side/2;
    c.fillText(name(),left+10,21);
    c.fillText('5″',left+9,side-16);
    c.fillRect(left+9,side-12,5*step,1.5);
    for(let j=0;j<side;j++){c.fillStyle=color((2*j/(side-1)-1));c.fillRect(left+j,side+11,1.15,6);}
    c.fillStyle=white;c.fillText(fmt(-top,2),left,side+34);c.textAlign='center';c.fillText('0',x,side+34);
    c.textAlign='right';c.fillText('+'+fmt(top,2),left+side,side+34);
    report(id,flux(v.center),[arc(Math.hypot(v.peak_x,v.peak_y)),flux(v.aperture_after-v.aperture_before),v.nframe+' / '+v.nvisit],
      chosen()==='25819'&&v.band==='W2'?t('В круге радиусом 6″ прирост равен +29,9 мкЯн, в 12″ он меняет знак до −18,3 мкЯн. Центральная компонента в подгонке остаётся положительной.','A 6″ radius gives +29.9 µJy and a 12″ radius gives −18.3 µJy. The fitted central component remains positive.'):
      t('По чётным и нечётным визитам центральный прирост равен ','Central increases from even and odd visits are ')+flux(v.even)+t(' и ',' and ')+flux(v.odd)+t('. Цветовая шкала нелинейная.','. The colour scale uses a square root.'));
  }
  function visits(){
    const id='visits46',a=rows('-omit').sort((u,v)=>u.visit-v.visit),base=rows('')[0];
    el('omit46').max=a.length-1;
    const r=a[+val('omit46')];put('omit46Out',r.visit);
    const lo=Math.floor(Math.min(base.center,...a.flatMap(x=>[x.center,x.separate]))/5)*5-2;
    const hi=Math.ceil(Math.max(base.center,...a.flatMap(x=>[x.center,x.separate]))/5)*5+2;
    const g=tauAxes(id+'Plot',[1,22],[lo,hi],ticks([1,6,11,16,22]),span(lo,hi,4,0),'n',43);
    g.marker(r.visit);hline(g,1,22,base.center);
    for(const [key,col] of [['center',green],['separate',violet]]){
      for(const u of a)g.dot(u.visit,u[key],col,r===u?5:2.7);
    }
    report(id,flux(r.center),[flux(base.low),flux(base.high),flux(r.separate)],
      name()+t('Исключено кадров — ','Frames excluded — ')+r.n+t('. Чётные и нечётные визиты могут различаться сильнее, чем варианты с одним пропуском.','. Even and odd visits can differ more than single-visit omissions.'));
  }
  function inject(){
    const id='inject46',src=val('where46');
    const a=rows('-inject').filter(r=>r.at===src&&r.shape===val('psf46'));
    const r=a[+val('extra46')];put('extra46Out',r.added);
    const y=src==='center'?[-15,330]:[-2,5];
    const g=tauAxes(id+'Plot',[0,300],y,ticks([0,100,200,300]),ticks(src==='center'?[0,100,200,300]:[-2,0,2,4]),'',41);
    hline(g,0,300,0);g.marker(r.added);
    line(g,a,v=>v.added,v=>v.center,green);for(const v of a)g.dot(v.added,v.center,green,v===r?4:2);
    report(id,flux(r.center,2),[arc(Math.hypot(r.dx,r.dy)),flux(r.neighbor,2),r.added?pc(Math.abs(r.center)<1e-9?0:r.center/r.added,2):'—'],
      name()+(chosen()==='1716222'?t('В подгонке учтены три соседние позиции в 6″.','The fit includes three neighbours within 6″.'):
        t('В радиусе 6″ нет других оптических компонент. Для этой проверки радиус расширен до 9″.','No other optical components lie within 6″. For this check the fit extends to 9″.')));
  }
  function margins(drift){
    const id=drift?'mix46':'error46',who=val('mixObj46'),field=drift?'drift46':'sigma46';
    const k=+val(field),z=drift?'drift':'k',scale=drift?100:1;
    const all=d['peers-mix-curves'].filter(r=>r.id===who&&r[drift?'k':'drift']===0);
    const values=Array.from(new Set(ts(all,r=>r[z]))).sort((a,b)=>a-b);
    const a=values.map(x=>{
      const min=b=>Math.min(...ts(all.filter(r=>r[z]===x&&r.band===b),r=>1e3*r.lo));
      return {x:x*scale,W1:min('W1'),W2:min('W2')};
    });
    const r=a[k],last=a[a.length-1].x;
    const yr=drift?[-60,70]:who==='1716222'?[-410,85]:[-110,60];
    const ty=drift?[-60,-30,0,30,60]:who==='1716222'?[-400,-300,-200,-100,0,60]:[-100,-50,0,50];
    const g=tauAxes(id+'Plot',[0,last],yr,ticks(drift?[0,25,50,75,100]:[0,1,2,3]),ticks(ty),drift?'%':'k',47);
    put(field+'Out',fmt(r.x,drift?1:2));
    hline(g,0,last,0);g.marker(r.x);
    for(const [key,col] of [['W1',green],['W2',violet]]){
      line(g,a,v=>v.x,v=>v[key],col);g.dot(r.x,r[key],col);
    }
    const limits=d['peers-mix-limits'].filter(q=>q.id===who&&q.param===(drift?'drift':'error'));
    const first=Math.min(...limits.map(q=>q.lo));
    const note=drift?(who==='1716222'?t('При размахе около 52,55 п. п. гарантия впервые исчезает в W1. В W2 запас положителен даже при произвольных весах.','W1 first loses its guarantee at a weight range near 52.55 percentage points. The W2 margin remains positive even with arbitrary weights.'):
      t('В 6″ нет других каталогизированных компонент. Неизменность графика не исключает неразрешённые источники.','No other catalogued components lie within 6″. A flat curve does not rule out unresolved sources.')):
      t('Расчёт допускает неблагоприятное сочетание ошибок во всех компонентах. Из отрицательного запаса не следует, что источник тускнел.','The calculation allows adverse errors in every component. A negative margin does not establish dimming.');
    report(id,flux(Math.min(r.W1,r.W2)),[flux(r.W1),flux(r.W2),drift?(who==='1716222'?'3':'0'):fmt(first,4)],target(who)+' · '+note);
  }
  listen(map,'object46','filter46','map46');
  listen(visits,'object46','filter46','omit46');
  listen(inject,'object46','filter46','where46','psf46','extra46');
  listen(()=>margins(true),'mixObj46','drift46');
  listen(()=>margins(false),'mixObj46','sigma46');
})();
