'use strict';
// Interpolate only along a saved clock trace. No interpolation between physical scenarios.
function field(trace,t,bit=1) {
  const i=bit===1?1:2;
  let l=0,r=trace.length-1;
  while(l<r) {
    const j=(l+r)>>1;
    if(trace[j][0]<t) l=j+1;
    else r=j;
  }
  // A high-order polynomial can introduce a spurious sign before the sharp rise.
  if(l>0 && l<5) {
    const a=trace[l-1],b=trace[l];
    return a[i]+(b[i]-a[i])*(t-a[0])/(b[0]-a[0]);
  }
  const start=Math.min(trace.length-6,Math.max(0,l-3));
  let total=0;
  for(let a=start;a<start+6;a++){
    let term=trace[a][i];
    for(let b=start;b<start+6;b++) if(b!==a) term*=(t-trace[b][0])/(trace[a][0]-trace[b][0]);
    total+=term;
  }
  return total;
}
if (typeof module!=='undefined') module.exports=field;
if (typeof document!=='undefined') (() => {
  const el=id=>document.getElementById(id);
  const set=(id,text)=>el(id).textContent=text;
  const fmt=(x,d=3)=>x.toFixed(d).replace('.',',').replace('-','−');
  const signed=x=>(x>0?'+':'')+fmt(x,5);
  const radio=name=>Number(document.querySelector(`[name="${name}"]:checked`).value);
  const rows=window.coupledData;
  const pairs=Array.from({length:601},(_,i)=>{
    const t=i/10000;
    return [t,Math.min(...rows.map(row=>Math.abs(field(row.trace,t))))];
  });
  function axes(id,endV,min,max,ticks) {
    const svg=el(id), w=svg.clientWidth, h=w<480?210:245;
    const left=37,right=w-28,top=14,bottom=h-36;
    const X=t=>left+t/endV*(right-left);
    const Y=v=>bottom-(v-min)/(max-min)*(bottom-top);
    const out=[];
    function line(x,y,a,b,stroke='#323236',dash='none'){
      out.push(`<path d="M${x} ${y}L${a} ${b}" stroke="${stroke}" stroke-dasharray="${dash}"/>`);
    }
    function label(x,y,t,anchor='middle') {
      out.push(`<text x="${x}" y="${y}" text-anchor="${anchor}">${t}</text>`);
    }
    for(const v of ticks){
      line(left,Y(v),right,Y(v),v===0?'#575761':'#29292d');
      label(left-6,Y(v)+4,String(v).replace('.',',').replace('-','−'),'end');
    }
    const n=endV===.06?(w<460?3:6):(w<460?2:5);
    for(let i=0;i<=n;i++){
      const t=i*endV/n;
      label(X(t),h-13,i===0?'0':fmt(t,endV===.06?2:3));
    }
    label(w,h-13,'T','end');
    function rect(x0,x1,y0,y1,color) {
      out.push(`<rect x="${X(x0)}" y="${Y(y1)}" width="${X(x1)-X(x0)}" height="${Y(y0)-Y(y1)}" fill="${color}"/>`);
    }
    function curve(data,col,color,dash=false) {
      const points=data.map(p=>X(p[0]).toFixed(2)+','+Y(p[col]).toFixed(2)).join(' ');
      out.push(`<polyline fill="none" stroke="${color}" stroke-width="${dash?1.45:2.35}" stroke-dasharray="${dash?'5 5':'none'}" points="${points}"/>`);
    }
    function marker(t,v,ok) {
      line(X(t),top,X(t),bottom,'#c7c7d0','3 5');
      out.push(`<circle cx="${X(t)}" cy="${Y(v)}" r="5.1" fill="${ok?'#8ce5bd':'#ff827d'}" stroke="#070707" stroke-width="1.4"/>`);
    }
    function finish(description){
      svg.setAttribute('viewBox',`0 0 ${w} ${h}`);
      svg.setAttribute('aria-label',description);
      svg.innerHTML=out.join('');
    }
    return {line,rect,curve,marker,finish,X,Y};
  }

  function draw() {
    const bit=radio('sign'), group=rows.filter(r=>r.duration===radio('duration'));
    const index=Number(el('dose').value);
    const row=group[index], ref=group[0];
    const time=Number(el('clock').value)/1e6;
    const noise=Number(el('noise').value)/100, limit=.4*noise;
    const y=field(row.trace,time,bit);
    const margin=(bit===1?y:-y)-limit;
    const values=rows.map(r=>Math.abs(field(r.trace,time,bit)));
    const minimum=Math.min(...values);
    set('timeRead',fmt(time,6)); set('strength',fmt(row.dose,2));
    set('noiseRead',fmt(noise,2)+' · 10⁻⁷');
    for(const [id,readout] of [['dose','strength'],['clock','timeRead'],['noise','noiseRead']]){
      el(id).setAttribute('aria-valuetext',el(readout).textContent);
    }
    document.querySelectorAll('[data-t]').forEach(btn=>btn.setAttribute('aria-pressed',btn.dataset.t===el('clock').value?'true':'false'));
    set('sample',signed(y));
    set('margin',signed(margin));
    set('result',margin>0?'Принят бит '+bit:'Нет запаса');
    el('result').closest('.readout').classList.toggle('uncertain',margin<=0);
    set('threshold','Порог '+fmt(limit,3));
    set('count',values.filter(x=>x>limit).length+' / '+rows.length);
    const passing=pairs.filter(p=>p[1]>limit);
    const span=passing.length?'Общий диапазон на сетке от '+fmt(passing[0][0],4)+' до '+fmt(passing.at(-1)[0],4)+'.':'При этой ошибке общего времени на сетке нет.';
    set('interval',span+' В выбранный момент минимум |Y| равен '+fmt(minimum,5)+'.');
    for(const [id,key] of [['mass','mass_front'],['exit','r_exit'],['center','t_center'],['metric','min_F4']]){
      set(id+'0',fmt(ref[key],5)); set(id,fmt(row[key],5));
    }
    const end=Math.ceil(row.trace.at(-1)[0]*20)/20;
    const a=axes('wave',end,-1.1,1.1,[-1,-.5,0,.5,1]);
    a.rect(0,end,-limit,limit,'#a9a9bc1e');
    a.curve(ref.trace,bit===1?1:2,'#adadb7',true);
    a.curve(row.trace,bit===1?1:2,'#bd9aff');
    a.marker(time,y,margin>0);
    a.finish('Время '+fmt(time,6)+', поле '+signed(y)+'. '+el('result').textContent);
    const b=axes('envelope',.06,0,.82,[0,.2,.4,.6,.8]);
    if(passing.length) b.rect(passing[0][0],passing.at(-1)[0],0,.82,'#8ce5bd12');
    b.line(b.X(0),b.Y(limit),b.X(.06),b.Y(limit),'#ccc','6 5');
    b.curve(pairs,1,'#8ce5bd');
    b.marker(time,minimum,minimum>limit);
    b.finish(el('interval').textContent);
  }

  el('dose').max=rows.filter(r=>r.duration===.08).length-1;
  document.querySelectorAll('input').forEach(e=>e.addEventListener('input',draw));
  document.querySelectorAll('[data-t]').forEach(b=>b.onclick=()=>{el('clock').value=b.dataset.t;draw()});
  el('reset').onclick=()=>{
    for(const input of document.querySelectorAll('input')) {
      if(input.type==='radio') input.checked=input.defaultChecked;
      else input.value=input.defaultValue;
    }
    draw();
  };
  el('envelope').onclick=e=>{
    const rect=el('envelope').getBoundingClientRect();
    el('clock').value=Math.round(600*(e.clientX-rect.left-37)/(rect.width-65))*100;
    draw();
  };
  new ResizeObserver(draw).observe(el('wave').parentNode);
  draw();
})();
