(() => {
  'use strict';
  const $=id=>document.getElementById(id),ru=document.documentElement.lang==='ru',T=(e,r)=>ru?r:e;
  const set=(id,x)=>{$(id).textContent=x;};
  const f=(n,d=3)=>n.toFixed(d).replace('.',ru?',':'.').replace('-','−');
  const mint='#8ce5bd',violet='#bd9aff',pink='#ff85c6',data=window.pocketData;
  const pi=Math.PI,cos=Math.cos,sin=Math.sin;
  function S(z){return z<0?0:z>1?1:z**3*(10+z*(6*z-15));}
  function Q(z){return z<0?0:z>1?z-.5:z**4*(2.5+z*(z-3));}
  const a=(t,H)=>Math.exp(H*.02*Q(t/.02-1));
  function radius(x,t,H){
    if(x<.1)return x*a(t,H);
    let R;
    if(x<.2){const p=S((x-.1)*10);R=a(t,H)*x*(1-p)+.2*p;}
    else if(x<.5)R=.2;
    else R=.2+(x-.2)*S((x-.5)*10);
    return x+(R-x)*S(t/.02);
  }
  function volume(t,H){
    if(t>=.02)return a(t,H)**3;
    // Integrate the flow of a small comoving element during the switch.
    const dt=(.02-t)/256;
    let total=0;
    for(let i=0;i<256;i++){
      const u=t+(i+.5)*dt;total+=dt*(1-S(u/.02))/(.65**1.5-1.5*u);
    }
    return Math.exp(3*total);
  }
  const cv=$('profile'),ctx=cv.getContext('2d');
  let yaw=.29,tilt=-.145,mouse,playing=false,last=0,task;
  function profile(){
    const t=+$('age').value/1000,H=+$('expansion').value;
    set('stamp',f(t));set('vol',volume(t,H).toLocaleString(ru?'ru':'en',{maximumFractionDigits:3})+' ×');
    set('phasePocket',t<.02?T('The central material contracts. The outer horizon is already present.','Вещество в центре сжимается. Внешний горизонт уже существует.'):
      t===.02?T('The central volume reaches a positive minimum. The transition is imposed.','Объём в центре достигает ненулевого минимума. Переход задан условием модели.'):
      t<.04?T('The core begins expanding. The link to the exterior retains a finite radius.','Ядро начинает расширяться. Соединение с внешней областью сохраняет конечный радиус.'):
      T('The core expands while the narrow section stays at R = 0.2. Both light fronts expand on sufficiently large spheres in the core.','Ядро растёт, а радиус узкой части остаётся равным 0,2. На достаточно больших сферах ядра расходятся оба световых фронта.'));
    const w=cv.clientWidth,h=cv.clientHeight,d=Math.min(2,devicePixelRatio||1);
    if(cv.width!==Math.round(w*d)||cv.height!==Math.round(h*d)){cv.width=w*d;cv.height=h*d;}
    ctx.setTransform(d,0,0,d,0,0);ctx.clearRect(0,0,w,h);
    const cy=cos(yaw),sy=sin(yaw),ct=cos(tilt),st=sin(tilt);
    const xscale=w*.86,yscale=Math.min(w*.215,h*.33);
    const point=(x,theta)=>{
      const dx=(Math.sqrt(x/1.04)-.5)*xscale, r=yscale*Math.log1p(4*radius(x,t,H))/Math.log(5);
      const yy=r*sin(theta),zz=r*cos(theta);
      const depth=cy*zz+sy*dx;
      return [w*.5+cy*dx-sy*zz,h*.5+ct*yy+st*depth,ct*depth-st*yy];
    };
    const mesh=(pts,rgb,alpha,width=1)=>{
      ctx.beginPath();
      for(const [x,y] of pts)ctx.lineTo(x,y);
      ctx.lineWidth=width;ctx.strokeStyle='rgba('+rgb+','+alpha+')';ctx.stroke();
    };
    const rgb=x=>x<.2?'140,244,202':x<.5?'165,162,210':'208,222,255';
    const count=124,steps=72,grid=[];
    for(let j=0;j<=count;j++){
      const x=1.04*(j/count)**2;
      grid.push(Array.from({length:steps+1},(_,i)=>point(x,i*2*pi/steps)));
    }
    // Keep the whole graph in frame even for a large core or an oblique view.
    let fit=1;
    for(const ring of grid)for(const [x,y] of ring){
      fit=Math.min(fit,.47*w/Math.abs(x-w/2),.47*h/Math.abs(y-h/2));
    }
    ctx.translate(w/2,h/2);ctx.scale(fit,fit);ctx.translate(-w/2,-h/2);
    for(let k=0;k<2;k++){
      for(let j=1;j<=count;j++){
        const x=1.04*(j/count)**2;
        const ring=grid[j];
        for(let i=0;i<steps;i++){
          const p=ring[i],q=ring[i+1],u=grid[j-1][i],front=cos((i+.5)*2*pi/steps)>0;
          if(+front!==k)continue;
          const line=front?.45:.15;
          if(j%2===0)mesh([p,q],rgb(x),line*(j%6===0?1:.52),.8);
          if(i%2===0)mesh([u,p],rgb(x),line*(i%6===0?1.5:.76),.85);
        }
      }
    }
    for(const x of [.1,1]){
      const ring=Array.from({length:129},(_,i)=>point(x,i*pi/64));
      ctx.shadowColor=x===1?violet:mint;ctx.shadowBlur=9;
      mesh(ring,x===1?'187,149,255':'137,246,206',.97,1.65);
      ctx.shadowBlur=0;
    }
    set('need','8π T(k,k) = 25 − H² = '+f(25-H*H,0));
    set('tension',f((H*H-25)*299792458**4/(8*pi*6.67430e-11*(6.01363556902279*149597870700)**2)/1e21,3));
  }
  const ticks=(vs,n)=>vs.map(x=>[x,x?f(x,n):'0']);
  function route(){
    const H=+$('expansion').value,limit=$('clockPocket').value==='limit',tr=limit?'limit':+$('clockPocket').value;
    const core=$('detail').value==='core';
    const pick=r=>r.H===H&&r.t_r===tr;
    const row=data.pocket.find(pick),pts=data['pocket-paths'].filter(pick);
    set('emitted',f(row.t_e,6));set('ratio',limit?'→ 0':f(row.frequency_ratio,5));
    const maxT=core?.065:.1;
    const chart=window.tauAxes('trackPocket',core?[0,maxT]:[-2.6,maxT],core?[0,.1]:[0,4.2],
      core?ticks([0,.02,.04,.06],2):ticks([-2.5,-1.5,-.5,0],1),
      core?ticks([0,.025,.05,.075,.1],3):ticks([0,1,2,3,4],0),'t',core?53:34);
    const values=pts.filter(p=>p.t>=(core?0:-2.6)&&p.t<=maxT).map(p=>[p.t,p.R]);
    chart.paint(values,mint,2.3);chart.marker(core?.02:0);
    if(core){
      chart.paint(Array.from({length:91},(_,i)=>{const t=.02+i*.0005;return [t,.006*a(t,H)];}),pink,1.6);
    }else{
      chart.dot(row.t_surface,row.x_surface,violet);
      chart.dot(row.t_e,4,mint,3);
    }
    if(!limit)chart.dot(tr,.006*a(tr,H),pink);
    set('readPocket',limit?
      T('This limiting ray approaches the receiver coordinate only as time tends to infinity. No finite readout occurs.','Предельный луч приближается к координате приёмника при бесконечном времени. Конечного события приёма нет.'):
      core?T('The dashed line marks the minimum at t = 0.02. Reception occurs at t = ','Штриховая линия отмечает минимум при t = 0,02. Приём при t = ')+f(tr,2)+'.':
      T('The violet dot marks entry into the dust at R = ','Фиолетовая точка отмечает вход в пыль при R = ')+f(row.x_surface)+T('. The dashed line marks the end of pure dust evolution.','. Штриховая линия отмечает конец чисто пылевой стадии.'));
  }
  function bit(){
    const sign=+$('signPocket').value,noise=+$('errorPocket').value/100;
    const scatter=540/(4096-540),err=noise+scatter;
    const g=window.tauAxes('marginPlot',[0,1],[-2,2],ticks([0,.25,.5,.75,1],2),ticks([-2,-1,0,1,2],0),'Δv/ε');
    const curve=Array.from({length:151},(_,i)=>[i/150,sign*sin(pi*i/150)**4]);
    const active=curve.slice(50,101);
    g.paint([...active.map(([u,y])=>[u,y+err]),...active.slice().reverse().map(([u,y])=>[u,y-err])],'#bd9aff55',0);
    g.paint(curve,mint,2);g.marker(1/3);g.marker(2/3);
    const margin=9/16-err;
    set('errorLabel',f(noise,2)+' A');set('margin',margin>0?f(Math.floor(margin*1000)/1000,3)+' A':'—');
    set('marginNote',margin>0?
      T('The sign is guaranteed. The receiver reads bit ','Знак гарантирован. Приёмник читает бит ')+(sign===1?'1.':'0.'):
      T('The bound includes zero. This estimate cannot guarantee a correct bit.','Граница допускает ноль. Эта оценка больше не гарантирует верное чтение.'));
  }
  function stop(){playing=false;cancelAnimationFrame(task);set('playPocket',T('Play','Запустить'));}
  function animate(now){
    if(!playing)return;
    const next=Math.min(180,(now-last)/65);
    $('age').value=Math.round(next);profile();
    if(next>=180)stop();else task=requestAnimationFrame(animate);
  }
  $('playPocket').onclick=()=>{
    if(playing){stop();return;}
    if(+$('age').value>=140)$('age').value=0;
    playing=true;last=performance.now()-65*+$('age').value;
    set('playPocket',T('Pause','Пауза'));task=requestAnimationFrame(animate);
  };
  $('age').oninput=()=>{stop();profile();};
  for(const b of document.querySelectorAll('[data-age]'))b.onclick=()=>{stop();$('age').value=b.dataset.age;profile();};
  $('homePocket').onclick=()=>{yaw=.29;tilt=-.145;profile();};
  cv.onpointerdown=e=>{mouse=[e.clientX,e.clientY,yaw,tilt];cv.setPointerCapture(e.pointerId);};
  cv.onpointerup=cv.onpointercancel=()=>{mouse=null;};
  cv.onpointermove=e=>{
    if(!mouse)return;
    yaw=mouse[2]+(e.clientX-mouse[0])*.007;tilt=mouse[3]+(e.clientY-mouse[1])*.007;profile();
  };
  cv.onkeydown=e=>{
    if(!['Home','ArrowLeft','ArrowRight','ArrowUp','ArrowDown'].includes(e.key))return;
    e.preventDefault();if(e.key==='Home')$('homePocket').click();
    yaw+=.08*((e.key==='ArrowRight')-(e.key==='ArrowLeft'));tilt+=.08*((e.key==='ArrowDown')-(e.key==='ArrowUp'));profile();
  };
  $('clockPocket').onchange=$('detail').onchange=route;
  $('expansion').onchange=()=>{profile();route();};
  $('signPocket').onchange=$('errorPocket').oninput=bit;
  const render=()=>{profile();route();bit();};
  addEventListener('resize',render);render();
})();
