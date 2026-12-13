(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const all = selector => Array.from(document.querySelectorAll(selector));
  const format = (v, places=2) => (v < 0 ? '−' : '') + Math.abs(v).toFixed(places);
  const sign = (v, places=2) => (v > 0 ? '+' : '') + format(v, places);
  const icon = (id,name) => $(id).querySelector('use').setAttribute('href','#'+name);
  const state = {x:7, w:0, corrected:true, labels:true};
  const scene = makeScene($('world'),state);
  let playing=false, speed=1, frame, elapsed, last, played=false;
  let view='bounce', graphVisible=false;
  const menu=document.querySelector('.hamburger');
  const closeNav=()=>{
    $('nav').classList.remove('open');
    menu.setAttribute('aria-expanded','false');
  };
  menu.onclick=()=>{
    menu.setAttribute('aria-expanded',String($('nav').classList.toggle('open')));
  };
  document.addEventListener('click',e=>{ if(!menu.contains(e.target)) closeNav(); });
  const links=all('nav a[href^="#"]');
  const sections=links.map(a=>document.querySelector(a.hash));
  function navigation(){
    if(document.body.classList.contains('zoom')) return;
    const id=sections.findLastIndex(s=>s.getBoundingClientRect().top<=window.innerHeight*.36);
    const end=window.innerHeight+window.scrollY>=document.documentElement.scrollHeight-2;
    links.forEach((a,i)=>{
      if(i===(end ? links.length-1 : Math.max(0,id))) a.setAttribute('aria-current','location');
      else a.removeAttribute('aria-current');
    });
  }
  window.addEventListener('scroll',navigation,{passive:true});
  navigation();

  function scrub(x) {
    state.x=Math.round(Math.max(-10,Math.min(state.corrected?10:0,x))*100)/100;
    const {a,rho,h}=Tau.slice(state.x,state.w,state.corrected) || {};
    $('A').textContent=a ? format(a,3) : '→ 0';
    $('rho').textContent=rho ? format(rho,3) : '→ ∞';
    $('rate').textContent=a ? sign(h,3) : '→ −∞';
    $('time').value=$('probe').value=state.x;
    const read=sign(state.x);
    $('xRead').textContent=$('probeRead').textContent=read;
    $('time').setAttribute('aria-valuetext',read);
    const pos=(state.x+10)*(state.corrected?5:10);
    const track=document.querySelector('.rail');
    const stops=state.corrected && state.x>0
      ? '#ccc 0 50%, #b38afa 50% '+pos+'%'
      : '#ccc 0 '+pos+'%';
    track.style.background='linear-gradient(to right,'+stops+',#38383c '+pos+'%)';
    all('[data-time]').forEach(b=>b.classList.toggle('active',Math.sign(+b.dataset.time)===Math.sign(state.x)));
    scene.redraw();
    if(graphVisible && view==='bounce') graph();
  }
  function pause(){
    playing=false;
    cancelAnimationFrame(frame);
    icon('launch','play');
    $('launch').lastElementChild.textContent=played && state.x>-10 && state.x<(state.corrected?10:0)?'Resume':'Run';
  }
  function tick(t){
    if(!playing) return;
    elapsed+=Math.min(100,t-last)*speed;
    last=t;
    // One unit of dimensionless time per second, with a short dwell at the minimum.
    const duration=state.corrected ? 20800 : 10000;
    const val=elapsed<10000 ? elapsed/1000-10 : Math.max(0,(elapsed-10800)/1000);
    scrub(elapsed>=duration ? (state.corrected ? 10 : 0) : val);
    if(elapsed>=duration) pause();
    else frame=requestAnimationFrame(tick);
  }
  $('launch').onclick=()=>{
    if(playing){pause();return;}
    if(!played || state.x>=10 || (!state.corrected && state.x>=0)) scrub(-10);
    elapsed=(state.x+10)*1000+(state.x>0?800:0);
    playing=played=true;
    last=performance.now();
    icon('launch','pause');
    $('launch').lastElementChild.textContent='Pause';
    frame=requestAnimationFrame(tick);
  };
  function jump(x){
    played=true;
    scrub(x);
    pause();
  }
  for (const id of ['time','probe']) $(id).oninput=e=>jump(+e.target.value);
  all('[data-time]').forEach(b=>b.onclick=()=>jump(+b.dataset.time));
  $('rewind').onclick=()=>jump(-10);
  $('speed').onclick=()=>{
    speed=speed===4 ? .5 : speed*2;
    $('speed').textContent=format(speed,speed<1 ? 1 : 0)+'×';
    $('speed').setAttribute('aria-label','Playback speed '+$('speed').textContent);
  };
  document.addEventListener('visibilitychange',()=>{ if(document.hidden && playing) pause(); });
  $('orient').onclick=scene.reset;
  $('full').onclick=()=>{
    const big=document.body.classList.toggle('zoom');
    $('full').title=big?'Exit full screen':'Full screen';
    $('full').setAttribute('aria-label',$('full').title);
    icon('full',big?'shrink':'expand');
  };
  document.addEventListener('keydown',e=>{
    if(e.key!=='Escape' || $('options').open) return;
    if(document.body.classList.contains('zoom')) $('full').click();
    closeNav();
  });
  $('settings').onclick=$('editModel').onclick=()=>{
    if(playing) pause();
    $('options').showModal();
  };
  $('options').onclick=e=>{
    const b=$('options').getBoundingClientRect();
    if(e.clientX<b.left || e.clientX>b.right || e.clientY<b.top || e.clientY>b.bottom) $('options').close();
  };
  $('closeOpt').onclick=$('done').onclick=()=>$('options').close();
  function settings(){
    const previous=state.corrected;
    state.w=[0,1/3,1][+$('fluid').value];
    state.labels=$('labels').checked;
    state.corrected=$('variant').value==='bounce';
    $('modeNote').textContent=state.corrected
      ? 'At x = 0 the scale factor reaches its minimum. The expansion is shown as a possible new branch.'
      : 'Without the correction, density diverges as x → 0⁻. The solution is undefined for x ≥ 0.';
    $('editModel').lastElementChild.textContent=$('fluid').selectedOptions[0].textContent;
    if(previous!==state.corrected) {
      played=false;
      $('time').max=$('probe').max=state.corrected?10:0;
      document.querySelector('.chapters').classList.toggle('short',!state.corrected);
      $('scaleFormula').innerHTML=state.corrected?'A = (1 + x²)<sup>1/[3(1+w)]</sup>':'A = (−x)<sup>2/[3(1+w)]</sup>, x &lt; 0';
      scrub(state.corrected?7:-3);
      pause();
      document.querySelector('[data-time="0"]').textContent=state.corrected?'Bounce':'Limit';
      document.querySelector('[data-time="10"]').hidden=!state.corrected;
    } else scrub(state.x);
  }
  for(const id of ['variant','fluid','labels']) $(id).onchange=settings;
  $('defaults').onclick=()=>{
    $('fluid').value='0'; $('variant').value='bounce'; $('labels').checked=true;
    speed=.5; $('speed').click();
    settings(); scene.reset(); played=false; scrub(7); pause();
  };

  const violet='#bd9aff', white='#e6e6ee', grey='#62626e';
  const line=(x,y,u,v,ink='#303036',dots='')=>
    `<path d="M${x} ${y}L${u} ${v}" stroke="${ink}" stroke-dasharray="${dots}" fill="none"/>`;
  const dot=(x,y,r,fill)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}"/>`;
  function figures() {
    let nodes=[], network='', shell='', branches='';
    const angle=2.39996323;
    for(let i=0;i<51;i++){
      const a=i*angle;
      const x=160+103*Math.sqrt(i/50)*Math.cos(a),y=68+62*Math.sqrt(i/50)*Math.sin(a);
      for(const [u,v] of nodes) if(Math.hypot(x-u,y-v)<38) network+=line(u,v,x,y,'#43434a');
      nodes.push([x,y]);
    }
    nodes.forEach(([x,y],i)=>network+=dot(x,y,i===0?5:i%5===0?2.6:1.6,i%5===0?violet:white));
    for(let i=-8;i<=8;i++){
      const rx=Math.abs(i)*7,ry=Math.sqrt(57*57-rx*rx);
      shell+=`<ellipse cx="160" cy="68" rx="${rx}" ry="57" fill="none" stroke="#555560" stroke-width=".7"/>
              <ellipse cx="160" cy="${68+rx*Math.sign(i)}" rx="${ry}" ry="${ry*.16}" fill="none" stroke="#737380" stroke-width=".7"/>`;
    }
    shell+='<circle cx="160" cy="68" r="16" stroke="white" fill="#050506"/>';
    for(const direction of [1,-1]) {
      const x=160+direction*77;
      shell+=line(160+direction*126,68,x,68,white)+line(x,68,x+direction*7,63,white)+line(x,68,x+direction*7,73,white);
    }
    function split(x,y,depth,alive) {
      if(depth<3) for(const side of [-1,1]){
        const Y=y+side*32/2**depth, pass=alive && (side<0 || depth===0);
        branches+=`<path d="M${x} ${y}C${x+37} ${y},${x+28} ${Y},${x+66} ${Y}" fill="none" stroke="${pass?violet:'#48484f'}" stroke-width="1.3"/>`;
        split(x+66,Y,depth+1,pass);
      }
      branches+=dot(x,y,alive?3.5:2.7,depth===0?white:alive?violet:grey);
    }
    split(61,68,0,true);
    $('mind').innerHTML=network;
    $('collapse').innerHTML=shell;
    $('tree').innerHTML=branches;
  }
  const percent=v=>v>0 && v<.00005?'< 0,01 %':format(100*v)+' %';
  const distance=d=>d<1?format(d*1000)+' mm':d>=1e6?format(d/1e6)+' thousand km':d>=1000?format(d/1000)+' km':format(d)+' m';
  const supernumber=n=>String(n).split('').map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹'['0123456789'.indexOf(c)] || '⁻').join('');
  const scientific=v=>v>=.001 && v<1000?format(v,3):format(v/10**Math.floor(Math.log10(v)))+' × 10'+supernumber(Math.floor(Math.log10(v)));
  const area=$('chart');
  function plot(xmarks,ymarks,curves,spot,xLabel,yLabel){
    const w=Math.max(276,area.clientWidth), h=Math.min(340,Math.max(230,w*.47));
    const l=46, t=23, r=w-21,b=h-36;
    const pos=(v,arr)=> (v-arr[0][0]) / (arr.at(-1)[0]-arr[0][0]);
    const X=x=>l+(r-l)*pos(x,xmarks), Y=y=>b+(t-b)*pos(y,ymarks);
    const label=(x,y,text,anchor='middle')=>`<text x="${x}" y="${y}" text-anchor="${anchor}">${text}</text>`;
    let svg=label(l,t-12,yLabel,'start')+label(r,h-1,xLabel,'end');
    for(const [v,name] of ymarks) svg+=line(l,Y(v),r,Y(v))+label(l-10,Y(v)+4,name,'end');
    for(const [v,name] of xmarks) svg+=line(X(v),b,X(v),b+5,grey)+label(X(v),b+19,name);
    for(const [points,ink,dash,markers] of curves){
      const path=points.map(([x,y])=>X(x).toFixed(2)+','+Y(y).toFixed(2)).join(' ');
      svg+=`<polyline points="${path}" fill="none" stroke="${ink}" stroke-width="2" stroke-dasharray="${dash||'none'}"/>`;
      if(markers) for(const [x,y] of points) svg+=dot(X(x),Y(y),4,ink);
    }
    if(spot){
      const [x,y]=spot;
      svg+=line(X(x),b,X(x),t,'#87878f','4 4')+dot(X(x),Y(y),7,'#24242a')+dot(X(x),Y(y),4.5,white);
    }
    area.setAttribute('viewBox','0 0 '+w+' '+h);
    area.innerHTML=svg;
  }
  const marks=values=>values.map(v=>[v,format(v,Number.isInteger(v)?0:1)]);
  const series=(n,point)=>Array.from({length:n+1},(_,i)=>point(i/n));
  const cosmic=series(160,k=>[Math.log10(1101)*k,Tau.age(1101**k-1)]);

  const massKg=()=>({earth:5.9722e24,sun:1.98847e30,unit:Tau.criticalMass(1)})[$('mass').value];
  // Export the current experiment, including non-default parameter values.
  function results(){
    const table=[];
    if(view==='bounce'){
      table.push('w,correction,x,A,r,h');
      for(let i=-100;i<=(state.corrected?100:-1);i++){
        const x=i/10, {a,rho,h}=Tau.slice(x,state.w,state.corrected);
        table.push([state.w,+state.corrected,x,a,rho,h]);
      }
    } else if(view==='inheritance'){
      const p=+$('errorP').value/1e5, mu=+$('mu').value, channel=$('channel').checked;
      const {q,m,survival,common}=Tau.lineage(1024,p,mu,channel);
      table.push('bits,channel,p,mu,n,q,m,independent,common');
      survival.forEach((s,i)=>table.push([1024,+channel,channel?p:'',mu,i,q,m,s,common[i]]));
    } else if(view==='baseline'){
      table.push('z,a,age_gyr');
      cosmic.forEach(([x,age])=>table.push([10**x-1,10**-x,age]));
    } else {
      const mass=massKg(), rs=Tau.schwarzschild(mass);
      table.push('mass_kg,Rs_m,R_m,C');
      for(let i=-200;i<=900;i++){
        const radius=10**(i/100);
        table.push([mass,rs,radius,rs/radius]);
      }
    }
    return table.join('\n')+'\n';
  }
  $('dataset').onclick=e=>{
    const link=e.currentTarget;
    const next=URL.createObjectURL(new Blob([results()],{type:'text/csv;charset=utf-8'}));
    link.href=next;
    link.download='tau-'+view+'.csv';
    setTimeout(()=>URL.revokeObjectURL(next),10000);
  };
  function graph() {
    let name,result;

    if(view==='bounce'){
      name='Scale factor A · '+(state.corrected?'with a bounce':'without a bounce');
      const f=x=>Tau.slice(x,state.w,state.corrected)?.a || 0;
      const classical=series(200,t=>[-10*(1-t),Tau.slice(-10*(1-t),state.w,false)?.a||0]);
      const curves=[[classical,state.corrected?grey:white,state.corrected?'5 4':'']];
      if(state.corrected) curves.push([series(400,t=>[20*t-10,f(20*t-10)]),violet]);
      const spot=state.corrected || state.x<0 ? [state.x,f(state.x)] : null;
      plot(marks([-10,-5,0,5,10]),marks([0,1,2,3,4,5]),curves,spot,'x','A');
      result=state.corrected ? 'At x = '+sign(state.x)+' the scale factor is A = '+format(f(state.x),3)+'. The dashed line shows classical collapse at the same w.' : 'In the classical model A approaches zero. The solution is undefined for x ≥ 0.';
    } else if(view==='inheritance'){
      const p=+$('errorP').value/1e5, mu=+$('mu').value, channel=$('channel').checked;
      $('errorP').disabled=!channel;
      $('pRead').textContent=channel?format(p*100,3)+' %':'—';
      $('errorP').setAttribute('aria-valuetext',$('pRead').textContent);
      $('muRead').textContent=format(mu,1);
      const {q,m,survival,common}=Tau.lineage(1024,p,mu,channel);
      name='Lineage survival probability';
      plot(marks([0,1,2,3,4,5,6]),marks([0,25,50,75,100]),[[common.map((s,i)=>[i,s*100]),'#a5a5ad','5 4'],[survival.map((s,i)=>[i,s*100]),violet,'',true]],null,'Generation','%');
      result=channel ? 'Probability of an exact copy per transmission is '+percent(q)+'. Expected number of exact copies m = '+format(m,3)+'. Survival to generation six with independent transmission is '+percent(survival[6])+', compared with '+percent(common[6])+' for a shared error before copying (dashed).' : 'Without a channel, transmission is impossible. The model excludes accidental matches with the original string.';
    } else if(view==='baseline'){
      const u=+$('redshift').value/1000;
      const z=1101**u-1,age=Tau.age(z);
      $('zRead').textContent=format(z,2);
      $('redshift').setAttribute('aria-valuetext',format(z));
      const ticks=[0,1,10,100,1100].map(z=>[Math.log10(1+z),z]);
      plot(ticks,marks([0,3,6,9,12,15]),[[cosmic,violet]],[Math.log10(1+z),age],'z','Gyr');
      name='Age t · log₁₀(1 + z) scale';
      result='At z = '+format(z)+' the age is '+(age>=1?format(age,3)+' billion':age>=.001?format(age*1000,2)+' million':format(age*1e6,1)+' thousand')+' years. Scale factor a = '+format(1/(1+z),5)+'.';
    } else {
      const r=10**+$('radius').value;
      const mass=massKg();
      const rs=Tau.schwarzschild(mass), L=Math.log10(rs);
      const ticks=[-2,0,3,6,9].map(v=>[v,'10'+supernumber(v)]);
      const yMarks=[-12,-9,-6,-3,0,3,6].map(v=>[v,'10'+supernumber(v)]);
      plot(ticks,yMarks,[[[[-2,0],[9,0]],grey,'5 4'],[[[-2,L+2],[9,L-9]],violet]],[Math.log10(r),L-Math.log10(r)],'R, m','C');
      $('radiusRead').textContent=distance(r);
      $('radius').setAttribute('aria-valuetext',distance(r));
      name='Compactness C · logarithmic axes';
      result='Rₛ = '+distance(rs)+', C = '+scientific(rs/r)+'. The dashed line marks C = 1. This criterion alone cannot establish a bounce.';
    }
    $('chartTitle').textContent=name;
    $('conclusion').textContent=result;
    area.setAttribute('aria-label',name+'. '+result);
  }
  all('[data-view]').forEach(button=>button.onclick=()=>{
    view=button.dataset.view;
    all('[data-view]').forEach(tab=>{
      const selected=tab===button;
      tab.setAttribute('aria-pressed',String(selected));
      $(tab.dataset.view).hidden=!selected;
    });
    graph();
  });
  for(const id of ['errorP','mu','channel','redshift','mass','radius']) $(id).oninput=graph;
  new IntersectionObserver(([entry])=>{graphVisible=entry.isIntersecting;if(graphVisible) graph();}).observe($('lab'));
  new ResizeObserver(graph).observe(area.parentElement);
  figures();
  settings();
  graph();
})();
