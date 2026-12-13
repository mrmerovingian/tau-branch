'use strict';
const studyModel={
  metric:(r,s)=>1-2.13/r+2.13/r**(s+1),
  normal:(x,mean,sigma)=>Math.exp(-.5*((x-mean)/sigma)**2)/(Math.sqrt(2*Math.PI)*sigma),
  reading(row,mode){
    if(mode==='fixed')return [row.mean_fixed,row.tv_fixed,row.p_fixed];
    if(mode==='square')return [row.mean,row.tv_square,row.p_square];
    return [row.mean,row.tv,row.p];
  },
  light:(row,sun)=>row.model_2p226kpc_mJy*sun
};
if(typeof module!=='undefined')module.exports=studyModel;
if(typeof document!=='undefined') (()=>{
  const $=id=>document.getElementById(id);
  const put=(id,v)=>$(id).textContent=v;
  const chosen=name=>document.querySelector(`input[name="${name}"]:checked`).value;
  const data=window.studies,mint='#8ce5bd',pink='#ff85c6',violet='#bf9dff',grey='#aaaab3';
  const fmt=(v,n=2)=>v.toFixed(n).replace('-','−');
  const short=v=>String(v).replace('-','−');
  const exp=n=>'10'+String(n).split('').map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'['0123456789-'.indexOf(c)]).join('');
  const lin=(a,b,N,fn)=>Array.from({length:N+1},(_,i)=>{let x=a+(b-a)*i/N;return [x,fn(x)]});
  function graph(id,domain,range,xt,yt,xname,yformat=short){
    const cv=$(id),ctx=cv.getContext('2d'),w=cv.clientWidth,h=cv.clientHeight;
    const scale=window.devicePixelRatio||1;
    cv.width=Math.round(w*scale);cv.height=Math.round(h*scale);
    ctx.setTransform(scale,0,0,scale,0,0);
    ctx.font='12px Menlo, monospace';ctx.lineJoin='round';
    const l=50,r=w-(xname.length>1?56:30),t=13,b=h-32;
    const X=x=>l+(r-l)*(x-domain[0])/(domain[1]-domain[0]);
    const Y=y=>b-(b-t)*(y-range[0])/(range[1]-range[0]);
    function draw(points,color,width=1,dash=[]){
      ctx.beginPath();ctx.strokeStyle=color;ctx.lineWidth=width;ctx.setLineDash(dash);
      for(const [x,y] of points)ctx.lineTo(x,y);
      ctx.stroke();ctx.setLineDash([]);
    }
    function line(pts,color,width=2,dash=[]){
      ctx.save();ctx.beginPath();ctx.rect(l-1,t-1,r-l+2,b-t+2);ctx.clip();
      draw(pts.map(([x,y])=>[X(x),Y(y)]),color,width,dash);ctx.restore();
    }
    function dot(x,y,color){
      ctx.fillStyle=color;ctx.beginPath();ctx.arc(X(x),Y(y),3.6,0,2*Math.PI);ctx.fill();
    }
    function label(x,y,s,align='center',color=grey){
      ctx.fillStyle=color;ctx.textAlign=align;ctx.fillText(s,x,y);
    }
    for(const y of yt){
      draw([[l,Y(y)],[r,Y(y)]],y===0?'#54545e':'#2c2c32');
      label(l-8,Y(y)+4,yformat(y),'right');
    }
    for(const x of xt){
      draw([[X(x),t],[X(x),b]],'#202026');label(X(x),h-9,short(x));
    }
    label(w-1,h-9,xname,'right');
    return {line,dot,label,X,Y,t,b,small:w<460};
  }
  function scatter(){
    const model=chosen('source'),focus=chosen('plot')==='focus';
    const stats=data.scatter.find(r=>r.model===model&&r.N===1600&&r.h===.05);
    const path=data['scatter-paths'].filter(r=>r.model===model);
    const inward=model==='directed';
    const narrow=$('tailplot').clientWidth<430;
    if(!focus){
      const ymin=inward?-26:-16;
      const g=graph('tailplot',[400,2100],[ymin,ymin+3],
        narrow?[400,1200,2000]:[400,800,1200,1600,2000],[0,1,2,3].map(j=>ymin+j),'v',exp);
      const pts=path.filter(p=>p.v>=400&&p.v<=2100);
      g.line(pts.map(p=>[p.v,Math.log10(Math.abs(p.outer))]),mint,2.6);
      g.line(pts.map(p=>[p.v,Math.log10(Math.abs(stats.outer2000)*(2000/p.v)**3)]),violet,1.5,[4,5]);
      for(const p of pts.filter(p=>p.v%400===0))g.dot(p.v,Math.log10(Math.abs(p.outer)),mint);
      put('waveTitle','Outer horizon, |rφ|');
      put('waveKey','Dashed line ∝ v⁻³');
      put('fitName','Amplitude decay exponent');
      put('fit',`p ≈ ${fmt(stats.p_late,3)}`);
      put('waveNote',`The fitted exponent in |rφ| ∝ v⁻ᵖ changes from ${fmt(stats.p_early,3)} over 800–1200 to ${fmt(stats.p_late,3)} over 1600–2100. These estimates cover finite intervals of v.`);
    }else{
      const ticks=inward?[-40,-30,-20,-10,0,10,20,30]:[-20,-10,0,10,20,30,40,50];
      const g=graph('tailplot',[100,2000],[ticks[0],ticks.at(-1)],
        narrow?[200,1000,1800]:[200,600,1000,1400,1800],ticks,'v',exp);
      const pts=path.filter(p=>p.v>=100&&p.v<=2000);
      const curve=pts.map(p=>[p.v,Math.log10(p.excess)]);
      const i=pts.findIndex(p=>p.excess>=1);
      g.line(curve.slice(0,i+1),mint,2.5);g.line(curve.slice(i),grey,1.7,[4,4]);
      g.line([[stats.v_focus,ticks[0]],[stats.v_focus,ticks.at(-1)]],pink,1,[3,4]);
      g.dot(stats.v_focus,0,pink);
      put('waveTitle','Change in focusing Z − 1');put('waveKey','Single ray');
      put('fitName','Doubling of Z');
      put('fit',`v ≈ ${fmt(stats.v_focus,1)}`);
      put('waveNote','Z measures the rate at which the transformed radius decreases along the ray. The pink dot marks a doubling of the initial value. The dashed line continues the solution along this ray. The threshold does not establish when information is lost.');
    }
    put('sourceNote',inward?'For inward emission we use the difference between the surface fields with and without self-gravity. On a fixed background this input produces no exterior wave before trapping.':'The transmitter on the contracting surface also emits an identical pulse outwards. This is a separate choice of initial data.');
    $('tailplot').setAttribute('aria-label',$('waveNote').textContent+' '+$('fit').textContent);
  }
  function pressure(){
    const s=Number(chosen('law'));
    const row=data.pressure.find(r=>r.s===s);
    const g=graph('metricplot',[1,2.6],[-.4,1],[1,1.4,1.8,2.2,2.6],[-.4,-.2,0,.2,.4,.6,.8,1],'y');
    g.line(lin(1,2.6,400,r=>studyModel.metric(r,s)),violet,2.6);
    put('degree',s+1);
    if(row.inner){
      for(const root of [row.inner,row.outer]){
        g.line([[root,-.4],[root,0]],mint,1,[3,4]);g.dot(root,0,mint);
      }
      put('roots',fmt(row.inner,4)+' · '+fmt(row.outer,4));
      put('metricNote',`The two points mark the roots before irradiation. For the prescribed flux with ΔM = 10⁻⁴, the matter model reaches its boundary Γ = 0 at v ≈ ${fmt(row.exit_v,3)}.`);
    }else{
      put('roots','No roots');
      put('metricNote','The minimum of f is positive. At this mass there is no inner horizon, so the proposed crossing mechanism does not apply.');
    }
    $('metricplot').setAttribute('aria-label',$('metricNote').textContent);
  }
  function noise(){
    const row=data.detector[Number($('case').value)],mode=chosen('clockMode'),square=mode==='square';
    const [mu,tv,p]=studyModel.reading(row,mode);
    const g=graph('noiseplot',square?[0,2.5]:[-2.5,2.5],[0,1],
        square?[0,.5,1,1.5,2]:[-2,-1,0,1,2],[0,.25,.5,.75,1],square?'|Z|':'Z');
    const gauss=(x,m)=>studyModel.normal(x,m,row.sigma);
    for(const sign of [-1,1]){
      const pts=lin(square?0:-2.5,2.5,350,x=>gauss(x,sign*mu)+(square?gauss(-x,sign*mu):0));
      g.line(pts,sign<0?violet:mint,sign<0?3:2.3,sign>0&&tv<.01?[6,5]:[]);
    }
    put('risk',fmt(p*100,3)+'%');
    put('noiseNote',`TV = ${fmt(tv,5)}. ${square?'The axis shows the magnitude of the reading, |Z| = √(Z²). Discarding the sign makes the distributions identical.':`Peak time T = ${fmt(row.arrival,5)}. The shift relative to the run without irradiation is ${fmt(row.delay,5)}.`}`);
    $('noiseplot').setAttribute('aria-label',$('noiseNote').textContent+' Error '+$('risk').textContent);
  }
  function thermal(){
    const rows=data.thermal,inj=data['thermal-injections'][1+Number($('light').value)];
    const L=inj.injected_Lsun;
    const g=graph('fluxplot',[12,26],[-1.2,1.55],[13,16,19,22,25],[-1,0,1],'μm',v=>short(10**v));
    for(const source of [false,true]){
      const color=source?pink:mint;
      const pairs=rows.map(r=>[r.pivot_um,Math.log10(source?studyModel.light(r,L):r.dered_mJy)]);
      g.line(pairs,color,1.4,source?[6,4]:[]);
      for(const p of pairs)g.dot(...p,color);
    }
    const limit=Math.min(...rows.map(r=>r.limit_Lsun));
    put('limit',fmt(limit,5)+' L☉');put('lightRead',short(L)+' L☉');
    $('light').setAttribute('aria-valuetext',$('lightRead').textContent);
    put('fluxNote',`At 20.795 μm the measured flux density is 0.377 ± 0.010 mJy. The additional source would contribute ${fmt(studyModel.light(rows[3],L),3)} mJy. ${L>limit?'The selected luminosity exceeds the upper limit.':'This test does not exclude the selected luminosity.'}`);
    put('injected',`For a simulated injection of ${short(L)} L☉, the test detected ${fmt(inj.flag_rate*100,2)}% of 10 000 signals. With no injection the false-positive rate was 0.93%.`);
    $('fluxplot').setAttribute('aria-label',$('fluxNote').textContent);
  }
  data.detector.forEach((row,i)=>{
    const label=row.family==='tail'?`Tail · k = ${row.k} · ΔM = ${short(row.energy)}`:
        row.dose?`Pulse · ΔV = ${short(row.duration)} · Λ = ${short(row.dose)}`:'No irradiation';
    $('case').add(new Option(label,String(i)));
    if(row.k===4&&row.energy===.001)$('case').value=String(i);
  });
  const draw=()=>{scatter();pressure();noise();thermal()};
  for(const el of document.querySelectorAll('input,select'))el.oninput=draw;
  draw();
  new ResizeObserver(draw).observe($('tailplot'));
})();
