(() => {
  'use strict';
  const el=id=>document.getElementById(id);
  const set=(id,value)=>el(id).textContent=value;
  const fmt=(x,d=2)=>x.toFixed(d).replace('-','−');
  const power=n=>'10'+String(n).replace(/[-0-9]/g,c=>c==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(c)]);
  function sci(value, precision=3) {
    if (!value) return '0';
    const [a,b]=value.toExponential(precision-1).split('e').map(Number);
    if (b>=-2 && b<=2) return String(Number(value.toPrecision(precision)));
    return (a===1?'':String(a).replace('-','−')+'·')+power(b);
  }
  function roundBound(value, up) {
    const scale=10**(3-Math.floor(Math.log10(value)));
    return (up?Math.ceil:Math.floor)(value*scale)/scale;
  }
  function percent(value) {
    return (value<.001?sci(value*100):String(Number((value*100).toPrecision(3))))+'%';
  }
  function read(id,format,log=false) {
    const x=log ? 10**Number(el(id).value) : Number(el(id).value);
    const text=format(x);
    el(id).setAttribute('aria-valuetext',text);
    set(id+'Read',text);
    return x;
  }
  function drawing(id,h) {
    const svg=el(id), w=svg.clientWidth;
    const parts=[];
    const add=code=>parts.push(code);
    const line=(x,y,r,b,color='#303036',dash='',width=1)=>
      add(`<path d="M${x} ${y}L${r} ${b}" stroke="${color}" stroke-width="${width}" stroke-dasharray="${dash||'none'}"/>`);
    const dot=(x,y,color='#fff',radius=4.5)=>
      add(`<circle cx="${x}" cy="${y}" r="${radius}" fill="${color}" stroke="#080809" stroke-width="1.4"/>`);
    const label=(x,y,t,anchor='middle',cls='')=>
      add(`<text x="${x}" y="${y}" class="${cls}" text-anchor="${anchor}">${t}</text>`);
    const finish=description=>{
      svg.setAttribute('viewBox',`0 0 ${w} ${h}`);
      svg.setAttribute('aria-label',description);
      svg.innerHTML=parts.join('');
    };
    return {w,h,add,line,dot,label,finish};
  }

  function plotFlux(geo,flow,mode) {
    const {w,h,add,line,dot,label,finish}=drawing('flux',el('flux').clientWidth>460?246:223);
    const none=mode==='none', curve=none?Horizon.tail(geo.g,'power'):flow;
    const maxV=300, max=Math.max(5,Math.ceil(curve.logB(maxV)/5)*5);
    const min=Math.min(-15,Math.floor(curve.logB(maxV)/5)*5);
    const x=v=>42+v/maxV*(w-74), y=b=>12+(h-52)*(max-b)/(max-min);
    const stride=max-min>30?10:5;
    for(let i=Math.ceil(min/stride)*stride;i<=max;i+=stride) {
      line(x(0),y(i),x(maxV),y(i),i===0?'#99999e':'#28282d',i===0?'5 5':'');
      label(x(0)-9,y(i)+4,i===0?'1':power(i),'end');
    }
    for(let i=0;i<=maxV;i+=w<430?100:50) {
      label(x(i),h-17,String(i));
      line(x(i),h-39,x(i),h-34,'#777');
    }
    label(w-2,h-17,'v','end','em');
    // B = 1 is a reference level. The outline remains visible for comparison at zero flux.
    const points=Array.from({length:301},(_,v)=>`${x(v).toFixed(2)},${y(curve.logB(v)).toFixed(2)}`).join(' ');
    add(`<defs><clipPath id="high"><rect width="${w}" height="${y(0)}"/></clipPath></defs>`);
    add(`<polyline points="${points}" fill="none" stroke="${none?'#67676f':'#bd9aff'}"
      stroke-width="2.4" stroke-dasharray="${none?'4 5':'none'}"/>`);
    if(none) {
      label(x(0)+8,y(0)-12,'B = 0','start','tag');
    } else {
      add(`<polyline points="${points}" fill="none" stroke="#ff827d" stroke-width="2.4" clip-path="url(#high)"/>`);
      dot(x(0),y(-10),'#bd9aff',4);
      const t=flow.crossing;
      if(t!==null && t<=maxV) {
        dot(x(t),y(0),'#ff827d');
        label(x(t)-8,y(0)-12,`v ≈ ${fmt(t,1)}`,'end','alert');
      }
    }
    finish(el('state').textContent+'. '+el('fluxNote').textContent);
  }

  function plotBand(a,bounds) {
    const {w,line,label,dot,finish}=drawing('band',102);
    const x=v=>17+(Math.log10(v)+9)*(w-34)/5;
    for(let i=-9;i< -4;i++) {
      for(let j=2;j<=9;j++) line(x(j*10**i),44,x(j*10**i),50,'#45454c');
    }
    line(x(1e-9),53,x(1e-4),53,'#45454c','',2);
    for(let i=-9;i<=-4;i++){
      line(x(10**i),40,x(10**i),50,'#94949b');
      label(x(10**i),80,power(i));
    }
    if (!bounds.empty) {
      const l=x(bounds.lower), r=x(bounds.upper);
      line(l,53,r,53,'#8ce5bd','',6);
      line(l,32,l,60,'#8ce5bd');
      line(r,32,r,60,'#8ce5bd');
    }
    line(x(a),25,x(a),55,'#bd9aff');
    dot(x(a),53,'#bd9aff',6);
    label(x(a),17,'α','middle','em');
    finish('Amplitude '+sci(a)+'. '+el('interval').textContent);
  }

  function plotPaths(geo) {
    const {w,h,line,label,dot,finish,add}=drawing('paths',el('paths').clientWidth>490?285:240);
    const x=u=>35+(u-.43)/.57*(w-52), y=t=>12+(1.04-t)/.61*(h-46);
    const t=geo.meet, inner=geo.eta;
    for(const k of [.5,.75,1]) {
      line(x(.43),y(k),x(1),y(k));
      label(x(.43)-7,y(k)+4,String(k),'end');
      label(x(k),h-12,String(k));
    }
    label(15,13,'η','middle','em');
    label(w-1,h-12,'u','end','em');
    line(x(1),y(.43),x(1),y(1.04),'#99999e','4 5');
    add(`<polygon points="${x(.47)},${y(.43)} ${x(1)},${y(.96)} ${x(1)},${y(1.04)} ${x(.43)},${y(.47)}" fill="#bd9aff" opacity=".12"/>`);
    line(x(.43),y(.43),x(1),y(1),'#bd9aff','',2.3);
    line(x(1),y(inner),x(1+inner-1.04),y(1.04),'#8ce5bd','',2.3);
    dot(x(1),y(inner),'#8ce5bd');
    dot(x(.88),y(.88),'#bd9aff');
    dot(x(t),y(t));
    label(x(1)-7,y(inner)+21,'Horizon','end','tag ok');
    label(x(.88)-8,y(.88)-6,'Readout','end','tag em');
    label(x(t)-9,y(t)+4,'Crossing','end','tag');
    label(x(.59),y(.50)+20,'Pulse','start','tag em');
    finish(`Crossing at η = ${fmt(t,6)}. Readout inside the dust at η = 0.88.`);
  }

  function draw() {
    const a=read('alpha',sci,true), noise=read('noise',sci,true), chi=read('chi',percent,true);
    const mode=document.querySelector('[name=tail]:checked').value;
    const sigma=read('sigma',v=>fmt(v,3)), p=read('power',v=>fmt(v,Number.isInteger(v)?0:1));
    const geo=Horizon.geometry(a), bounds=Horizon.bounds(a,noise,chi);
    const flow=Horizon.tail(geo.g,mode,sigma,p);
    const none=mode==='none', exp=mode==='exp';
    el('powerControl').hidden=mode!=='power';
    el('expControl').hidden=!exp;
    set('state',none?'No external flux':flow.bounded?'Bounded density':'Divergent density');
    set('profile',none?'L = 0':exp?'L ∝ exp(−σv)':'L ∝ (1 + v/10)⁻ᵖ');
    set('detail',none?'No amplification. The energy of the signal itself still requires assessment.':
      flow.bounded?`Decay offsets amplification. The threshold is σ ≈ ${fmt(2*geo.g,6)}.`:
      flow.integrable?'The integrated flux is finite even though the local density grows without bound.':
      'Amplification near the horizon outpaces flux decay. The integral over the ingoing null coordinate also diverges.');
    set('fluxNote',none?'Zero density lies outside the logarithmic scale. The plot shows a power law with p = 4 for comparison.':
      flow.bounded?'The purple curve stays below the reference level B = 1. This test covers one amplification mechanism.':
      `The density reaches B = 1 at v ≈ ${fmt(flow.crossing,2)}. The reference level allows comparison across models.`);
    set('interval',bounds.empty?'No overlap':`${sci(roundBound(bounds.lower,true),4)} < α ≤ ${sci(roundBound(bounds.upper,false),4)}`);
    set('energy',sci(geo.energy));
    set('field','≥ '+sci(roundBound(geo.field,false),4));
    set('stress','≤ '+sci(roundBound(100*geo.stress,true),4)+'%');
    set('shift',sci(geo.innerShift,4));
    set('bounce','+'+sci(geo.bounceShift,4));
    set('critical',fmt(2*geo.g,7));
    set('meeting',fmt(geo.meet,6));
    set('innerTime',fmt(geo.eta,6));
    set('verdict',bounds.empty?'Empty interval.':!bounds.fits?'Outside the interval.':
      !flow.bounded?'A divergence occurs at the horizon.':none?'The model distinguishes the sign.':'Both conditions hold.');
    set('reason',bounds.empty?'The bounds are inconclusive for this error and tolerance.':
      a<=bounds.lower?'The lower bound on the detector amplitude does not exceed the error.':
      a>bounds.upper?'The upper bound on density exceeds the tolerance. The exact outcome is unknown.':
      !flow.bounded?'The amplitude lies in the green interval. Regularity along the path to the receiver remains unresolved.':
      none?'The green interval satisfies the error and local density bounds.':
      'Readout requires the total error, including the contribution from the external flux, to remain within ν.');
    plotFlux(geo,flow,mode);
    plotBand(a,bounds);
    plotPaths(geo);
  }
  document.querySelectorAll('input').forEach(input=>input.addEventListener('input',draw));
  el('defaults').onclick=()=>{
    for(const input of document.querySelectorAll('input')) {
      if(input.type==='radio') input.checked=input.defaultChecked;
      else input.value=input.defaultValue;
    }
    draw();
  };
  new ResizeObserver(draw).observe(el('flux').parentElement);
  draw();
})();
