// A schematic surface of revolution, distinct from the numerical bounce model.
(() => {
 const el=document.querySelector('#surface'),ctx=el.getContext('2d');
 const get=id=>document.getElementById(id), TAU=2*Math.PI;
 let w,h,dpr,phi=.38,tilt=.42,roll=-.32,timer=0,visible=true,down=null,phase=.36,auto=!matchMedia('(prefers-reduced-motion:reduce)').matches;
 const C=Math.cos,S=Math.sin;
 let seed=311;
 const rng=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)/4294967296);
 const stars=Array.from({length:660},()=>[rng(),rng(),rng()]);
 function size(){
  w=el.clientWidth;h=el.clientHeight;dpr=Math.min(devicePixelRatio||1,2);
  el.width=w*dpr;el.height=h*dpr;ctx.setTransform(dpr,0,0,dpr,0,0);render();
 }
 function render(){
  const z=Math.min(w/2.84,h/2.79),cx=w*.5,cy=h*.49,rot=roll+.035*S(phase);
  ctx.clearRect(0,0,w,h);
  ctx.fillStyle='white';
  for(const [i,j,s] of stars){ctx.globalAlpha=.08+.44*s*s;ctx.fillRect(i*w,j*h,.25+s*.94,.25+s*.94)}
  ctx.globalAlpha=1;
  const p=(x,y,v)=>{
   let b=y*C(tilt)-v*S(tilt),l=y*S(tilt)+v*C(tilt),f=z/(1-.115*l);
   return [cx+f*(x*C(rot)-b*S(rot)),cy-f*(x*S(rot)+b*C(rot)),l]
  };
  const point=(t,a,r=1)=>{
   let rr=(.151+.837*Math.pow(Math.abs(t),1.84))*r;
   return p(rr*C(a),t*.925,rr*S(a))
  };
  function line(pts,color,weight,close=false){
   ctx.beginPath();ctx.moveTo(...pts[0].slice(0,2));
   for(let j=1;j<pts.length;j++)ctx.lineTo(pts[j][0],pts[j][1]);
   if(close)ctx.closePath();ctx.strokeStyle=color;ctx.lineWidth=weight;ctx.stroke()
  }
  function halo(x,y,r,c){
   let g=ctx.createRadialGradient(x,y,0,x,y,r);g.addColorStop(0,c);g.addColorStop(1,'#08090900');ctx.fillStyle=g;ctx.fillRect(x-r,y-r,r*2,r*2)
  }
  halo(cx,cy,z*.69,'#6bad9e35');
  ctx.setLineDash([3,6]);line([p(0,-1.36,0),p(0,1.36,0)],'#90999880',.85);
  for(let y of [-1,1])line(Array.from({length:161},(_,j)=>point(y,j*TAU/160,1.115)),'#90999866',.8);
  ctx.setLineDash([]);
  function dot(t,a,r,col){
   const [x,y]=point(t,a);halo(x,y,r*6,col+'60');ctx.fillStyle=col;ctx.beginPath();ctx.arc(x,y,r,0,TAU);ctx.fill();
  }
  for(let side of [-1,1]){
   const ink=side===1?'180,158,255':'130,255,213';
   for(let i=0;i<=52;i++){
    let t=i/52*side;
    let a=i===52?.89:.12+.38*(1-i/52);
    const ps=Array.from({length:113},(_,j)=>point(t,TAU*j/112));
    line(ps,'rgba('+ink+','+a+')',i===52?1.35:.72);
   }
   for(let i=0;i<84;i++){
    const a=i*TAU/84+phi;
    const ps=Array.from({length:45},(_,j)=>point(j/44*side,a+side*(.14*S(j/44*3)+j/44*.12)));
    line(ps,'rgba(229,239,235,'+(.12+.33*(.5+.5*S(a)))+')',.68)
   }
   for(let j=0;j<390;j++){
    const t=(Math.sin(j*365.91)+1)*.5*side;
    let [x,y]=point(t,j*2.399+phi+.35*t);
    ctx.fillStyle=j%3?'#f5fffa86':'rgba('+ink+',.76)';ctx.fillRect(x,y,j%4?1:1.6,j%4?1:1.6);
   }
  }
  line(Array.from({length:100},(_,i)=>point(0,i*TAU/99)),'#f8fffa',1.6);
  for(let j=0;j<3;j++){
   const ray=t=>phi+j*2.094+t*.71;
   const a=Array.from({length:101},(_,i)=>point(i/50-1,ray(i/50-1)));
   line(a,'#f6fffe8a',1.2);
   let t=2*((phase*.29+j*.333)%1)-1;
   dot(t,ray(t),3.25,'#f9fffe');
  }
  for(const j of [-1,1])dot(j,phi+.12*j,3,j===1?'#c8b6ff':'#9affd7');
 }
 function clock(ms){
  timer=0; if(!auto||!visible||document.hidden)return;
  if(!down){phase+=.011;phi+=.004;render()} schedule();
 }
 function schedule(){if(!timer&&auto&&visible&&!document.hidden)timer=requestAnimationFrame(clock)}
 function sync(){get('motion').textContent=auto?'Ⅱ':'▷';get('motion').setAttribute('aria-pressed',auto);schedule()}
 new ResizeObserver(size).observe(el);
 new IntersectionObserver(([v])=>{visible=v.isIntersecting;schedule()}).observe(el);
 document.addEventListener('visibilitychange',schedule);
 el.addEventListener('pointerdown',e=>{down=[e.clientX,e.clientY,phi,tilt];el.setPointerCapture(e.pointerId)});
 el.addEventListener('pointermove',e=>{if(!down)return;phi=down[2]+.012*(e.clientX-down[0]);tilt=Math.min(1.26,Math.max(-1.26,down[3]+.008*(e.clientY-down[1])));render()});
 el.onpointerup=el.onlostpointercapture=()=>{down=null};
 el.addEventListener('keydown',e=>{if(!e.key.startsWith('Arrow'))return;e.preventDefault();phi+=(e.key==='ArrowRight')*.15-(e.key==='ArrowLeft')*.15;tilt+=(e.key==='ArrowUp')*.09-(e.key==='ArrowDown')*.09;render()});
 get('motion').onclick=()=>{auto=!auto;sync()};get('reset').onclick=()=>{phase=.36;phi=.38;tilt=.42;render()};
 size();sync();
})();
