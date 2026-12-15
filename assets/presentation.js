// All paths and data are local. Coordinates on the banner come from probe.csv.
(() => {
'use strict';
const D = window.branchData, $=id=>document.getElementById(id);
const ru=document.documentElement.lang==='ru', T=(a,b)=>ru?a:b;
const num=(x,n=3)=>x.toFixed(n).replace('.',ru?',':'.');
const tau=Math.PI*2;
let lightMode,mint,purple,white,muted,grid;
function palette(){
 lightMode=document.documentElement.dataset.theme==='light';
 [mint,purple,white,muted,grid]=lightMode
   ?['#00684a','#66379c','#19231f','#47554f','#cbd4cc']
   :['#99f1c8','#c3a8ff','#eff4f1','#9da6a2','#292e2b'];
}
palette();window.addEventListener('branch-theme',palette);
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
function stage(id,paint) {
 const el=$(id),ctx=el.getContext('2d');
 let w=0,h=0;
 function render(){ctx.clearRect(0,0,w,h);paint(ctx,w,h)}
 function resize(){
   const scale=Math.min(2,devicePixelRatio||1);
   w=el.clientWidth;h=el.clientHeight;
   if(!w||!h)return;
   el.width=Math.round(w*scale);el.height=Math.round(h*scale);
   ctx.setTransform(scale,0,0,scale,0,0);render();
 }
 window.addEventListener('branch-theme',render);
 new ResizeObserver(resize).observe(el);resize();return render;
}
function line(c,pts,stroke,width=1,dash=[]){
 if(!pts.length)return;
 c.beginPath();c.moveTo(...pts[0]);for(let i=1;i<pts.length;i++)c.lineTo(...pts[i]);
 c.setLineDash(dash);c.strokeStyle=stroke;c.lineWidth=width;c.stroke();c.setLineDash([]);
}
function dot(c,x,y,r,color){
 c.beginPath();c.arc(x,y,r,0,tau);c.fillStyle=color;c.fill();
}
function text(c,s,x,y,align='left',color=muted,px=12){
 c.font=px+'px ui-monospace,Menlo,monospace';c.textAlign=align;c.textBaseline='middle';c.fillStyle=color;c.fillText(s,x,y);
}
const profile=D.trace, canvas=$('surface'), frame=$('frame'), play=$('motion');
const motion=matchMedia('(prefers-reduced-motion: reduce)');
let tilt=.56, roll=-.61, pos=300, auto=!motion.matches, onScreen=true, drag=null;
const angle=Array.from({length:161},(_,j)=>[Math.cos(tau*j/160),Math.sin(tau*j/160)]);
function shape(c,w,h){
 const cs=Math.cos(roll),sn=Math.sin(roll),a=Math.sin(tilt),b=Math.cos(tilt);
 const raw=(i,j)=>{
   const [t,r]=profile[i], [x,y]=angle[j],u=1.51*t*b-r*x*a,v=r*y;
   return [u*cs-v*sn,u*sn+v*cs];
 };
 let left=1e4,top=1e4,right=-1e4,bottom=-1e4;
 for(let i=0;i<=512;i+=8)for(let j=0;j<160;j+=4){
    const [x,y]=raw(i,j);
    left=Math.min(left,x);right=Math.max(right,x);top=Math.min(top,y);bottom=Math.max(bottom,y);
 }
 const scale=Math.min(.89*w/(right-left),.87*h/(bottom-top));
 const cx=w*.5-scale*(right+left)/2,cy=h*.5-scale*(bottom+top)/2;
 const point=(i,j)=>{let [x,y]=raw(i,j);return [cx+scale*x,cy+scale*y]};
 const ring=(i,j1=0,j2=160)=>Array.from({length:j2-j1+1},(_,j)=>point(i,j+j1));
 const center=i=>[cx+scale*1.51*profile[i][0]*b*cs,cy+scale*1.51*profile[i][0]*b*sn];
 const selected=Math.round(pos), [tx,rr]=profile[selected];
 // Static graticule, two-sided meridians and rings of areal radius r(t).
 const step=w>460?24:17;
 c.fillStyle=grid;for(let x=12;x<w;x+=step)for(let y=12;y<h;y+=step)c.fillRect(x,y,1,1);
 const [sx,sy]=center(512);
 const light=c.createRadialGradient(sx,sy,scale*.15,sx,sy,scale*1.32);
 light.addColorStop(0,'rgba(174,191,186,.015)'); light.addColorStop(.66,'rgba(179,194,189,.058)');light.addColorStop(1,'rgba(35,45,40,0)');
 c.fillStyle=light;c.fillRect(0,0,w,h);
 line(c,[center(0),center(512)],'#999e9866',.8,[4,6]);
 for(let side=0;side<2;side++){
   for(let i=0;i<=512;i+=4){
     const strength=(.24+.76*i/512)*(side?.60:.22);
     const clr=(lightMode?'rgba(15,43,35,':'rgba(223,236,233,')+strength+')';
     if(side){line(c,ring(i,0,40),clr,.69);line(c,ring(i,120,160),clr,.69)}
     else line(c,ring(i,40,120),clr,.6);
   }
   for(let j=0;j<160;j+=2){
     if((angle[j][0]>=0)!==!!side)continue;
     const pts=[];
     for(let i=0;i<=512;i+=8)pts.push(point(i,j));
     line(c,pts,white+(side?'8c':'4d'),j%10===0?.95:.48);
   }
 }
 // The last orbit is the end of the computed segment. No interior is extrapolated.
 const edge=ring(512);
 c.beginPath();edge.forEach(p=>c.lineTo(...p));c.closePath();c.fillStyle=lightMode?'rgba(233,235,229,.95)':'rgba(8,10,10,.91)';c.fill();
 for(let k=0;k<8;k++){
   const faint=edge.map(([x,y])=>[sx+(x-sx)*(1-.038*k),sy+(y-sy)*(1-.038*k)]);
   line(c,faint,(lightMode?'rgba(25,35,31,':'rgba(200,210,206,')+(.13-.015*k)+')',.65);
 }
 line(c,edge,white,1.6);
 line(c,ring(256),purple,1.45);
 line(c,ring(0),white,1.1);
 c.shadowBlur=13;c.shadowColor=lightMode?'#8ecab0':'#72ffbd';line(c,ring(selected),mint,2);c.shadowBlur=0;
 for(let j of [0,40,80,120])dot(c,...point(selected,j),2.4,mint);
 for(const [i,s,col,corner] of [[0,'P',white,0],[256,'A₀',purple,1],[512,'S',white,2]]){
   const p=ring(i).reduce((best,p)=>p[1] < best[1]?p:best);
   const x=clamp(p[0]+(corner===2?32:-33),14,w-25),y=Math.max(13,p[1]-24);
   line(c,[p,[x,y]],col,.75);dot(c,...p,2,col);text(c,s,x+(corner===2?6:-6),y,corner===2?'left':'right',col,13);
 }
 frame.value=selected;
 $('slice').textContent='t '+num(tx)+'   /   r '+num(rr);
}
const drawSurface=stage('surface',shape);
let last=0,raf=0;
function step(tm){
 raf=0;
 if(!auto||!onScreen||document.hidden)return;
 if(!last||tm-last>=36){
    pos=(pos+Math.min(70,last?tm-last:0)*.035)%513;
    pos=Math.min(512.499,pos);
    drawSurface();last=tm;
 }
 raf=requestAnimationFrame(step);
}
function sync(){
 play.textContent=auto?'Ⅱ':'▷';
 play.setAttribute('aria-pressed',String(auto));
 play.title=play.ariaLabel=auto?T('Остановить','Pause'):T('Запустить','Play');
 if(raf)cancelAnimationFrame(raf);raf=0;last=0;
 if(auto&&onScreen&&!document.hidden)raf=requestAnimationFrame(step);
}
new IntersectionObserver(([e])=>{onScreen=e.isIntersecting;sync()}).observe(canvas);
document.addEventListener('visibilitychange',sync);
motion.addEventListener('change',e=>{if(e.matches){auto=false;sync()}});
play.onclick=()=>{auto=!auto;sync()};
$('reset').onclick=()=>{roll=-.61;tilt=.56;pos=256;auto=false;sync();drawSurface()};
frame.oninput=()=>{auto=false;pos=+frame.value;sync();drawSurface()};
canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,tilt,roll]};
canvas.onpointermove=e=>{if(!drag)return;tilt=clamp(drag[2]+(e.clientX-drag[0])*.008,.07,1.25);roll=drag[3]+(e.clientY-drag[1])*.006;drawSurface()};
canvas.onpointerup=canvas.onpointercancel=canvas.onlostpointercapture=()=>{drag=null};
canvas.onkeydown=e=>{
 if(e.key==='Home')return $('reset').click();
 if(!e.key.startsWith('Arrow'))return;
 e.preventDefault();tilt=clamp(tilt+(e.key==='ArrowLeft'?-.09:e.key==='ArrowRight'?.09:0),.07,1.25);
 roll+=e.key==='ArrowUp'?-.09:e.key==='ArrowDown'?.09:0;drawSurface();
};
sync();
function axes(ctx,w,h,x0,x1,y0,y1,xs,ys,xt,yt,log=false){
 const l=w<360?38:50,r=w-15,t=31,b=h-42;
 const x=v=>l+(r-l)*(v-x0)/(x1-x0);
 const map=v=>log?Math.log(v):v;
 const y=v=>b-(b-t)*(map(v)-map(y0))/(map(y1)-map(y0));
 const tick=v=>String(v).replace('.',ru?',':'.');
 text(ctx,yt,l,10,'left',white,11);
 text(ctx,xt,r,h-7,'right',white,11);
 for(const v of xs){
   line(ctx,[[x(v),b],[x(v),t]],grid,1);text(ctx,tick(v),x(v),b+15,'center',muted,11);
 }
 for(const v of ys){
   line(ctx,[[l,y(v)],[r,y(v)]],v===0?'#808782':grid,1);text(ctx,tick(v),l-8,y(v),'right',muted,11);
 }
 return {x,y,l,r,t,b};
}
const limit=stage('limitPlot',(c,w,h)=>{
 const {x,y,t,b}=axes(c,w,h,1,1.32,.01,300,[1,1.1,1.2,1.3],h<320?[.01,.1,1,10,100,300]:[.01,.03,.1,.3,1,3,10,30,100,300],T('Радиус b','Radius b'),T('Порог G','Threshold G'),true);
 const [u,g]=D.curve[+$('bSlider').value-1001];
 const pts=D.curve.map(([r,G])=>[x(r),y(G)]);
 if(pts.some(p=>!Number.isFinite(p[1])||p[1]<t-1e-6||p[1]>b+1e-6))throw new RangeError('R2 curve exceeds plot bounds');
 const gradient=c.createLinearGradient(0,t,0,b);
 gradient.addColorStop(0,mint+'42');gradient.addColorStop(1,mint+'06');
 c.beginPath();c.moveTo(x(1.001),b);for(const p of pts)c.lineTo(...p);c.lineTo(x(1.308),b);c.fillStyle=gradient;c.fill();
 line(c,pts,mint,2.35);
 const xb=x(Math.sqrt(12/7));
 line(c,[[xb,t],[xb,b]],purple,1,[3,4]);
 text(c,'B = '+num(Math.sqrt(12/7),4),xb-5,t+9,'right',purple,11);
 line(c,[[x(u),b],[x(u),y(g)],[x(1),y(g)]],white+'88',1,[4,5]);
 for(const r of [1.1,1.15,1.2,1.25,1.3])dot(c,x(r),y(D.curve[Math.round(r*1000)-1001][1]),3.3,white);
 dot(c,x(u),y(g),7,lightMode?'#f2f4ef':'#0d100f');dot(c,x(u),y(g),5,mint);
 $('bval').textContent=num(u);$('gval').textContent=num(g,4);
 for(const a of document.querySelectorAll('[data-radius]'))a.closest('tr').classList.toggle('current',+a.dataset.radius===+$('bSlider').value);
});
$('bSlider').oninput=limit;
for(const btn of document.querySelectorAll('[data-radius]'))btn.onclick=()=>{$('bSlider').value=btn.dataset.radius;limit()};
let zoom=false;
const cloud=stage('cloudPlot',(c,w,h)=>{
 const {x,y,l,r,b,t}=axes(c,w,h,1,1.55,0,zoom?.14:1.45,[1,1.15,1.3,1.45],zoom?[0,.04,.08,.12]:[0,.3,.6,.9,1.2],T('Граница R2','R2 bound'),zoom?T('Запас до границы','Margin'):T('Радиус в симуляции','Simulated radius'));
 c.save();c.beginPath();c.rect(l,t,r-l,b-t);c.clip();
 if(!zoom){
   c.fillStyle=lightMode?'#97353719':'#5a23263d';c.beginPath();c.moveTo(l,t);c.lineTo(l,y(1));c.lineTo(x(1.45),t);c.fill();
   line(c,[[l,y(1)],[x(1.45),t]],white,1,[4,4]);
 }
 for(const [i,j,n] of D.density){
   const cap=1+(i+.5)/300,rad=(j+.5)/200;
   c.fillStyle=(lightMode?'rgba(0,85,59,':'rgba(133,246,190,')+Math.min(.95,.17+.20*Math.log(n))+')';
   c.fillRect(x(cap)-1,y(zoom?cap-rad:rad)-1,2.1,2.1);
 }
 for(const pt of D.target)dot(c,x(pt[4]),y(zoom?pt[5]:pt[3]),zoom?3:2.5,purple);
 const a=D.probe,px=x(a.cap),py=y(zoom?a.gap:a.b);
 dot(c,px,py,5.2,lightMode?'#f2f4ef':'#111');dot(c,px,py,3.2,white);
 line(c,[[px,py],[px+18,py+(zoom?-22:20)],[px+43,py+(zoom?-22:20)]],white,.8);
 text(c,'92415',px+49,py+(zoom?-22:20),'left',white,11);c.restore();
});
for(const id of ['overview','closer'])$(id).onclick=()=>{zoom=id==='closer';$('overview').setAttribute('aria-pressed',String(!zoom));$('closer').setAttribute('aria-pressed',String(zoom));cloud()};
const lab=stage('labPlot',(c,w,h)=>{
 const {x,y,b,t}=axes(c,w,h,0,2,-.14,1.08,[0,.5,1,1.5,2],[0,.5,1],T('Время z','Time z'),T('Смещение y','Displacement y'));
 const sample=D.lab[+$('labRange').value],z=sample[0];
 for(let i=1;i<=2;i++){
    const at=x(i===1?.6:.7),clr=i===1?mint:purple;
    line(c,[[at,t],[at,b]],clr,.8,[3,4]);
    line(c,D.lab.map(p=>[x(p[0]),y(p[i])]),clr,2);
    dot(c,x(z),y(sample[i]),4.3,clr);
 }
 line(c,[[x(z),t],[x(z),b]],white,.9,[3,4]);
 $('labtime').textContent=num(z,3);$('yA').textContent=num(sample[1],4);$('yB').textContent=num(sample[2],4);
});
$('labRange').oninput=lab;
})();
