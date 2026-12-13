'use strict';
if(typeof document!=='undefined') (()=>{
  const el=id=>document.getElementById(id);
  const text=(id,val)=>el(id).textContent=val;
  const fmt=(x,n=3)=>x.toFixed(n).replace('-','−');
  const radio=name=>document.querySelector(`input[name="${name}"]:checked`).value;
  const doses=[0,.05,.1,.15,.2,.24];
  const mint='#8ce5bd',violet='#bd9aff',pink='#ff85c6';
  let row,bit,mask,playing=false,stamp=0,frame,events,screen;
  function axes(id){
    const canvas=el(id),ctx=canvas.getContext('2d'),dpr=window.devicePixelRatio||1;
    const W=canvas.clientWidth,H=canvas.clientHeight;
    canvas.width=Math.round(W*dpr);canvas.height=Math.round(H*dpr);
    ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.font='12px Menlo, monospace'; ctx.lineJoin='round';
    const line=(pts,color,width=1,dash=[])=>{
      ctx.beginPath();ctx.lineWidth=width;ctx.strokeStyle=color;ctx.setLineDash(dash);
      for(const [x,y] of pts)ctx.lineTo(x,y);
      ctx.stroke();ctx.setLineDash([]);
    };
    const label=(x,y,s,align='center',color='#adadb5')=>{
      ctx.textAlign=align;ctx.fillStyle=color;ctx.fillText(s,x,y);
    };
    return {ctx,W,H,line,label};
  }
  function heat(){
    const canvas=document.createElement('canvas');
    canvas.width=1025;canvas.height=401;
    const ctx=canvas.getContext('2d'),pixels=ctx.createImageData(1025,401);
    if(mask)row.path.forEach((r,i)=>{
      const [start,hex]=r[4].split(':');
      for(let j=0;j<hex.length;j+=2){
        const val=(parseInt(hex.slice(j,j+2),16)-128)*mask;
        const loc=((400-Number(start)-j/2)*1025+i)*4;
        const color=val>0?[140,229,189]:[189,154,255];
        pixels.data.set([...color,Math.min(255,Math.round(255*Math.abs(val/120)**.62))],loc);
      }
    });
    ctx.putImageData(pixels,0,0);
    return canvas;
  }
  function position(){
    const i=Number(el('cursor').value), t=(i-440)/400, pt=row.path[i];
    text('moment','η '+fmt(t,4));
    el('cursor').setAttribute('aria-valuetext',fmt(t,4));
    const {ctx,W,H,line,label}=axes('map'), left=27,right=W-27,top=13,bottom=H-30;
    const X=j=>left+j*(right-left)/1024, Y=r=>bottom-r*(bottom-top)/4;
    for(const r of [0,1,2,3,4]){
      line([[left,Y(r)],[right,Y(r)]],r===0?'#52525a':'#29292e');
      label(left-9,Y(r)+4,String(r),'right');
    }
    for(const time of W<460?[-1,-.5,0,.5,1]:[-1,-.75,-.5,-.25,0,.25,.5,.75,1,1.25]){
      const x=X(440+400*time);
      line([[x,bottom],[x,bottom+4]],'#6c6c76');
      label(x,H-9,String(time).replace('-','−'));
    }
    label(W-3,H-9,'η','right');
    line([[X(440),top],[X(440),bottom]],'#66666d',1,[2,5]);
    ctx.drawImage(screen,left,top,right-left,bottom-top);
    line(row.path.map((r,j)=>[X(j),Y(r[0])]),'#eeeeef',1.5);
    line(row.path.map((r,j)=>[X(j),Y(r[2])]).filter((_,j)=>row.path[j][2]>=0),pink,2,[5,3]);
    line([[X(i),top],[X(i),bottom]],'#b4b4c2',1,[3,4]);
    ctx.beginPath();ctx.arc(X(i),Y(pt[0]),3.7,0,2*Math.PI);ctx.fillStyle='white';ctx.fill();
    let stage=t< -1.04?'The transmitter is off.':t<=-.96?'The transmitter sets the sign of the ingoing wave.':
      t<-.04?'The ball contracts. The transmitter is off and the wave travels towards the centre.':
      t<=.04?`At the centre, the normalised time derivative of the field is ${fmt(mask*pt[1],1)}.`:
      t<(row.dose?(.60-row.duration):.96)?'The wave travels outwards after the bounce.':
      row.dose && i<events.cross?'External radiation travels towards the signal.':
      row.dose && i===events.cross?'The signal meets the central ray of the ingoing radiation.':
      t<.96?'The wave approaches the surface from inside.':t<1.05?'The pulse crosses the surface.':
      i<events.read-10?'The wave travels towards the receiver.':`The field at the detector is Y ≈ ${fmt(mask*pt[3],4)}.`;
    if(!mask) stage='Control run without encoding. The scalar field vanishes.';
    text('focus',`Ball radius in units of its minimum value is ${fmt(pt[0],3)}. ${stage}`);
    el('map').setAttribute('aria-label',el('focus').textContent);
    for(const b of document.querySelectorAll('[data-event]')) b.setAttribute('aria-pressed',String(events[b.dataset.event]===i));
  }
  function trace(){
    const phase=Number(el('phase').value);
    const res=receiver(row.wave,bit,phase);
    text('phaseRead',fmt(phase/20000,5));
    el('phase').setAttribute('aria-valuetext',fmt(phase/20000,5));
    text('received',res.hit?'Received bit '+(res.hit[1]>0?'1':'0'):'No signal');
    text('peak',mask?`Peak |Y| ≈ ${fmt(row.peak,5)}`:'Y = 0');
    text('reading',res.hit?`Without noise the first trigger occurs at T ≈ ${fmt(res.hit[0],5)}. The grey dashed line marks the detector threshold.`:
      'Without encoding the field stays below threshold. The geometry on the map corresponds to the run with a signal.');
    const {ctx,W,H,line,label}=axes('trace'), t0=row.arrival-.062,t1=row.arrival+.044;
    const left=38,right=W-18,top=12,bottom=H-32;
    const X=t=>left+(right-left)*(t-t0)/(t1-t0),Y=y=>top+(bottom-top)*(1.08-y)/2.16;
    for(const v of [-1,-.5,0,.5,1]){
      const limit=Math.abs(v)===.5;
      line([[left,Y(v)],[right,Y(v)]],limit?'#a0a0aa':'#32323a',1,limit?[4,5]:[]);
      label(left-8,Y(v)+4,String(v).replace('-','−'),'right');
    }
    const stride=W<460?.04:.02;
    const safe=mask && readWindow(row.wave,bit);
    if(safe){
      ctx.fillStyle='rgba(140,229,189,.095)';
      ctx.fillRect(X(safe.start),top,X(safe.end)-X(safe.start),bottom-top);
    }
    text('guarantee',safe?'The green band marks a reliable readout interval of length '+fmt(safe.end-safe.start,5)+'. A sampling period of 0.005 guarantees a sample in this interval at any phase.':'For a vanishing field and the assumed error bound there is no false trigger.');
    for(let j=Math.ceil(t0/stride);j*stride<t1-.004;j++)label(X(j*stride),H-10,fmt(j*stride,2));
    label(W-3,H-10,'T','right');
    line(row.wave.filter(([t])=>t>=t0&&t<=t1).map(p=>[X(p[0]),Y(mask*p[1])]),mask>=0?mint:violet,2.3);
    for(const a of res.samples)if(a[0]>=t0&&a[0]<=t1){
      ctx.beginPath();ctx.arc(X(a[0]),Y(a[1]),a===res.hit?5.2:2.8,0,Math.PI*2);
      ctx.fillStyle=a===res.hit?pink:'white';ctx.fill();
    }
    el('trace').setAttribute('aria-label',el('reading').textContent);
  }
  function update(){
    const q=doses[Number(el('dose').value)], dt=Number(radio('duration'));
    row=window.transitData.find(r=>r.dose===q && (!q || r.duration===dt));
    bit=radio('bit');mask=bit==='off'?0:bit==='1'?1:-1;
    text('doseRead',fmt(q,2));el('dose').setAttribute('aria-valuetext',fmt(q,2));
    text('vend',q?fmt(row.v_end,2):'—');text('mass',q?fmt(row.mass_added,7):'0');
    text('cut',fmt(window.transitData.find(r=>r.duration===dt&&r.dose>0).critical,6));
    const idx=values=>values.reduce((best,v,i)=>v>values[best]?i:best,0);
    const crossing=idx(row.path.map(r=>{
      if(r[2]<0)return -1;
      const [a,z]=r[4].split(':'), j=(Math.round(r[2]*100)-Number(a))*2;
      return j<0||j>=z.length?0:Math.abs(parseInt(z.slice(j,j+2),16)-128);
    }));
    events={input:40,turn:440,cross:crossing,read:idx(row.path.map(r=>r[3]))};
    document.querySelector('[data-event=cross]').disabled=!q||!mask;
    screen=heat();position();trace();
  }
  function stop(){
    playing=false;cancelAnimationFrame(frame);text('run','Play');
  }
  function tick(now){
    if(!playing)return;
    const j=Math.round((now-stamp)/9);
    el('cursor').value=Math.min(1024,j);position();
    if(j>=1024) stop();else frame=requestAnimationFrame(tick);
  }
  el('run').onclick=()=>{
    if(playing){stop();return;}
    playing=true;text('run','Pause');
    const at=Number(el('cursor').value);
    stamp=performance.now()-(at>=1024?0:at)*9;
    frame=requestAnimationFrame(tick);
  };
  for(const b of document.querySelectorAll('[data-event]'))b.onclick=()=>{
    stop();el('cursor').value=events[b.dataset.event];position();
  };
  el('map').onclick=e=>{
    stop();const rect=el('map').getBoundingClientRect();
    el('cursor').value=Math.round(1024*(e.clientX-rect.left-27)/(rect.width-54));position();
  };
  el('cursor').oninput=()=>{stop();position()};
  el('phase').oninput=trace;
  for(const e of document.querySelectorAll('[name=bit],[name=duration],#dose'))e.oninput=update;
  el('reset').onclick=()=>{
    stop();
    for(const e of document.querySelectorAll('input')){
      if(e.type==='radio')e.checked=e.defaultChecked;else e.value=e.defaultValue;
    }
    update();
  };
  update();
  new ResizeObserver(()=>{position();trace()}).observe(el('map'));
})();
