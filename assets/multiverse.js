(() => {
  'use strict';
  const $=id=>document.getElementById(id),lang=document.documentElement.lang,ru=lang==='ru';
  const tr=(en,russian)=>ru?russian:en;
  const {tree,survival,limit,hash}=window.generations;
  const canvas=$('cosmos'),ctx=canvas.getContext('2d'),PI=Math.PI,TAU=2*PI;
  const clamp=(x,l=0,r=1)=>Math.min(r,Math.max(l,x));
  const ease=x=>clamp(x)**2*(3-2*clamp(x));
  const fmt=(x,n=2)=>x.toLocaleString(lang,{maximumFractionDigits:n});
  const percent=x=>x>0&&x<.0001?'<0'+(ru?',':'.')+'01%':x<1&&x>.9999?
    '>99'+(ru?',':'.')+'99%':fmt(x*100)+'%';
  let w,h,scale,k=3,p=1,seed=73,treeTime=4,phase=0,inside=false,playing=false,
      yaw=.13,pitch=-.42,zoom=1,focus='',last=0,spots=[],nodes=[],byId,stars=[],particles=[],time=0;
  const palette=['238,242,255','139,248,209','177,147,255','114,170,255','242,153,207'];
  const rgba=(rgb,a)=>'rgba('+rgb+','+clamp(a)+')';
  function random(s) {
    return ()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};
  }
  const rng=random(92557);
  for(let i=0;i<1450;i++)stars.push([rng(),rng(),rng(),rng()]);
  for(let i=0;i<3000;i++) {
    const theta=rng()*TAU,z=rng()*2-1,rad=Math.sqrt(1-z*z),a=rng(),b=rng();
    particles.push({x:rad*Math.cos(theta),y:rad*Math.sin(theta),z,a,b,theta});
  }
  function glow(c,x,y,r,rgb,a) {
    if(r<.01)return;
    const gradient=c.createRadialGradient(x,y,0,x,y,r);
    for(const [t,m] of [[0,1],[.12,.55],[.34,.17],[.65,.04],[1,0]])gradient.addColorStop(t,rgba(rgb,a*m));
    c.fillStyle=gradient;c.fillRect(x-r,y-r,2*r,2*r);
  }
  function globe(rgb,idx) {
    const el=document.createElement('canvas'),size=512,b=size/2,rad=146,rand=random(732+idx);
    el.width=el.height=size;
    const c=el.getContext('2d');c.translate(b,b);
    glow(c,0,0,b,rgb,.74);
    const skin=c.createRadialGradient(0,0,0,0,0,rad);
    for(const [t,a] of [[0,.91],[.55,.45],[.84,.09],[.96,.18],[.995,.66],[1,.23]])
      skin.addColorStop(t,rgba(rgb,a));
    c.fillStyle=skin;c.beginPath();c.arc(0,0,rad,0,TAU);c.fill();
    c.globalCompositeOperation='lighter';
    c.rotate(.46*idx-.47);
    for(let i=-6;i<=6;i++){
      const v=i*.147;
      c.beginPath();c.ellipse(0,v*rad*.94,rad*Math.sqrt(1-v*v),rad*.32*Math.sqrt(1-v*v),0,0,TAU);
      c.strokeStyle=rgba(rgb,.18);c.lineWidth=1.1;c.stroke();
    }
    for(let i=0;i<10;i++){
      c.beginPath();c.ellipse(0,0,rad,rad*Math.abs(Math.cos(i*PI/10))+.01,0,0,TAU);
      c.strokeStyle=rgba(rgb,.135);c.stroke();
    }
    for(let i=0;i<4600;i++) {
      const rr=rad*Math.pow(rand(),.66),t=rand()*TAU;
      const u=t+rr*.041,swirl=i%2?1:.53;
      const x=rr*Math.cos(u),y=rr*Math.sin(u)*swirl;
      const pt=.32+rand()**5*2.05;
      c.fillStyle=rgba(rgb,.13+rand()*.73);
      c.fillRect(x,y,pt,pt);
    }
    glow(c,0,0,rad*.54,'248,252,255',.86);
    return el;
  }
  const globes=palette.map(globe);
  function layout() {
    nodes=tree(k,p,5,seed);
    byId=new Map(nodes.map(node=>[node.id,node]));
    const distances=[0,2.72,4.77,6.47,7.88,9.1];
    for(const node of nodes) {
      const i=node.level,a=byId.get(node.parent),r=distances[i];
      if(!i){Object.assign(node,{x:0,y:0,z:0,r:1.08,a:0,tint:0});continue;}
      const arc=TAU/k**i,odd=hash(12,node.id)-.5;
      const angle=k===1?-.7+i*.36:
        (i===1?-1.43+(+node.id-1)*arc:a.a+(+node.id.at(-1)-(k+1)/2)*arc)+odd*Math.min(.15,arc*.24);
      const radius=r+(hash(37,node.id)-.5)*.47;
      const x=radius*Math.cos(angle),y=radius*Math.sin(angle);
      const z=(a.z*.46+Math.sin(angle*2.3+.7*i)*.63+(hash(42,node.id)-.5)*1.7);
      const size=Math.min([1.08,.71,.47,.31,.206,.14][i],.34*arc*radius)*(.89+hash(91,node.id)*.22);
      const tint=i===1?+node.id:i>2&&hash(345,node.id)<.35?(+node.id[0]%4+1):a.tint;
      Object.assign(node,{a:angle,x,y,z,r:size,tint});
    }
    if(!byId.has(focus))focus='';
    $('again').disabled=!inside&&(p===0||p===1);
  }
  let cy,sy,cp,sp;
  function project(x,y,z) {
    const xx=cy*x+sy*z,zz=cy*z-sy*x,yy=cp*y-sp*zz,depth=sp*y+cp*zz;
    const unit=scale*25/(25-depth);
    return {x:w/2+xx*unit,y:h/2+8+yy*unit,z:depth,unit};
  }
  function line(x,y,u,v,color,weight=1){
    ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(u,v);ctx.lineWidth=weight;ctx.strokeStyle=color;ctx.stroke();
  }
  function filament(a,b,rgb,f,active,id) {
    const dx=b.x-a.x,dy=b.y-a.y,len=Math.hypot(dx,dy);
    if(len<.1 || f<=0)return;
    const nx=-dy/len,ny=dx/len,bend=len*(hash(1,id)-.5)*.31;
    const width=Math.min(a.size,b.size,len*.25),thin=width<4,arms=thin?1:width<9?4:11;
    const strength=active?1:.68;
    const at=(t,s)=> {
      const arch=4*t*(1-t);
      const radius=(.10+.88*(1-arch)**2)*width;
      const shift=bend*arch+s*radius;
      return [a.x+dx*t+nx*shift,a.y+dy*t+ny*shift];
    };
    for(let j=0;j<arms;j++) {
      const m=arms===1?0:2*j/(arms-1)-1;
      ctx.beginPath();
      for(let t=0;t<=18;t++)ctx.lineTo(...at(f*t/18,m));
      ctx.strokeStyle=rgba(rgb,strength*(thin?.58:Math.abs(m)<.05?.92:.34));
      ctx.lineWidth=active?1.5:.84;ctx.stroke();
    }
    if(!thin) {
      const t=f<1?f:(time*.29+hash(0,id))%1,[u,v]=at(t,0);
      glow(ctx,u,v,6+width*.28,rgb,.76);ctx.fillStyle='#fff';ctx.fillRect(u-.9,v-.9,1.8,1.8);
    }
  }
  function plotTree() {
    const visible=nodes.filter(a=>!a.level||a.level-1<treeTime);
    const bounds=Math.max(1,...visible.map(a=>a.level===0?1.7:
       [1.7,4,5.85,7.28,8.55,9.7][a.level-1]+ease(treeTime-a.level+1)*[0,2.3,1.85,1.43,1.27,1.15][a.level]));
    scale=zoom*Math.min(w*.444,(h-99)*.475)/bounds;
    const all=[];
    for(const a of visible) {
      const q=project(a.x,a.y,a.z);
      q.size=a.r*q.unit;q.node=a;q.f=clamp(1+treeTime-a.level);
      a.view=q;all.push(q);
    }
    ctx.globalCompositeOperation='lighter';
    for(const q of all) {
      const a=q.node;
      if(!a.level)continue;
      const parent=byId.get(a.parent);
      const highlight=focus.startsWith(a.id);
      filament(parent.view,q,highlight?palette[0]:palette[a.tint],ease(q.f*1.45),highlight,a.id);
    }
    ctx.globalCompositeOperation='source-over';
    spots=[];
    for(const v of all.sort((a,b)=>a.z-b.z)){
      const {x,y,node:a}=v,s=v.size*ease((v.f-.53)/.47);
      if(s<=.02)continue;
      const rgb=palette[a.tint],r=1.755*s;
      ctx.globalAlpha=clamp(.94+v.z*.038,.52,1);
      if(s>3) {
        ctx.beginPath();ctx.arc(x,y,s*.99,0,TAU);ctx.fillStyle='#030408';ctx.fill();
        ctx.drawImage(globes[a.tint],x-r,y-r,2*r,2*r);
      } else {
        ctx.beginPath();ctx.arc(x,y,Math.max(.7,s),0,TAU);ctx.fillStyle=rgba(rgb,.91);ctx.fill();
      }
      if(s>7) {
        ctx.save();ctx.translate(x,y);ctx.rotate(.6*Math.sin(a.a+time*.15)+pitch);
        ctx.beginPath();ctx.ellipse(0,0,s*1.36,s*.34,0,0,PI);ctx.lineWidth=.8;
        ctx.strokeStyle=rgba(rgb,.76);ctx.stroke();
        ctx.restore();
      }
      if(a.id===focus && a.level) {
        ctx.strokeStyle='#fff';ctx.lineWidth=1;ctx.beginPath();ctx.arc(x,y,Math.max(8,s+5),0,TAU);ctx.stroke();
      }
      spots.push({x,y,s,id:a.id});
    }
    ctx.globalAlpha=1;
  }
  const sphere=window.assembly.model();
  const knots=[0,0,0,33,40,74,100,100];
  function interior() {
    if(phase>=2) {
      const i=Math.floor(phase),f=knots[i]+(phase-i)*(knots[Math.min(7,i+1)]-knots[i]);
      window.drawAssembly(ctx,w,h,sphere,f,yaw,pitch,zoom,clamp((phase-6.25)/.75));
      return;
    }
    scale=zoom*Math.min(w*.37,(h-95)*.37)/5;
    const rgb=palette[byId.get(focus).tint||1],life=ease(phase),join=ease(phase-1);
    const pts=[],shift=hash(931,focus)*TAU,rot=shift+time*.17;
    const cx=w/2,cy=h/2+8;
    ctx.globalCompositeOperation='lighter';
    for(let i=0;i<particles.length;i++) {
      const a=particles[i],j=i%9,th=TAU*j/9+rot*.55;
      const sph=5*(.36+.64*Math.cbrt(a.a)),rad=3.74+(j%2)*.65,span=(1-join)*(.3+.85*a.b)+join*2.74;
      const q=(1-life)*sph+life*span;
      const x=a.x*q+life*(1-join)*rad*Math.cos(th);
      const y=a.y*q+life*(1-join)*rad*Math.sin(th);
      const z=a.z*q+life*(1-join)*Math.sin(2*th)*2;
      const q1=project(x,y,z);
      const size=clamp((.008+.042*a.b**5)*q1.unit,.49,3.7);
      pts.push(q1);ctx.fillStyle=rgba(i%5?rgb:palette[2],.21+a.a*.65);
      ctx.fillRect(q1.x,q1.y,size,size);
      if(i<84)glow(ctx,q1.x,q1.y,size*9,rgb,.44);
    }
    for(let i=0;i<145;i++){
      const a=pts[i];
      for(let j=i+1;j<145;j++){
        const b=pts[j],d=Math.hypot(a.x-b.x,a.y-b.y,scale*(a.z-b.z));
        const weight=(1-d/(scale*(1.27+join*.95)));
        if(weight>0)line(a.x,a.y,b.x,b.y,rgba(rgb,.58*weight),.72);
      }
    }
    glow(ctx,cx,cy,scale*6,rgb,.23+.68*join);
    ctx.globalCompositeOperation='source-over';
  }
  function draw(){
    ctx.clearRect(0,0,w,h);
    const spin=yaw+(playing?Math.sin(time*.24)*.08:0);
    cy=Math.cos(spin);sy=Math.sin(spin);cp=Math.cos(pitch);sp=Math.sin(pitch);
    for(const [x,y,z,b] of stars){
      ctx.fillStyle=rgba(palette[0],.04+.49*b**3);
      ctx.fillRect(((x+.035*z*sy+1)%1)*w,((y+.035*z*sp+1)%1)*h,.45+z,.45+z);
    }
    if(inside)interior();else plotTree();
  }
  const phaseIndex=()=>phase>6.25?7:Math.floor(phase);
  const phases=ru?[
    ['Расширение','Новая область расширяется. По гипотезе её физическая эволюция и есть вычислительный процесс.'],
    ['Жизнь','Разум создаёт симуляции, чтобы учиться. В них возникают живые системы со своим опытом.'],
    ['Единый разум','Системы обмениваются информацией. В этом сценарии они объединяются и стремятся расти без предела.'],
    ['Сбор вещества','Разум поглощает вещество и строит из него небиологическую сеть. Рост массы обеспечивает приток материи.'],
    ['Порог давления','При радиусе 100 а.е. масса достигает '+fmt(sphere.M_solar/1e6,1)+' млн солнечных. По условию сеть перестаёт поддерживать давление. Начинается коллапс.'],
    ['Горизонт','Через '+fmt(sphere.center_s/3600)+' ч горизонт событий возникает в центре. Через '+fmt(sphere.surface_s/3600)+' ч после начала падения его пересекает поверхность.'],
    ['Сингулярность','К '+fmt(sphere.end_s/3600)+' ч радиус стремится к нулю. Кривизна расходится. Здесь заканчивается классическое решение.'],
    ['Гипотеза','Разум отделяется от исходного пространства-времени и растёт в безграничной пустоте. Уравнения такого перехода пока неизвестны.']
  ]:[
    ['Expansion','A new region expands. In the hypothesis, its physical evolution is itself a computation.'],
    ['Life','A mind builds simulations to learn. Living systems develop their own experiences within them.'],
    ['Collective mind','The systems exchange information. In this scenario they unite and seek unbounded growth.'],
    ['Gathering matter','The mind captures matter to build a nonbiological network. The incoming material supplies the additional mass.'],
    ['Pressure limit','At a radius of 100 AU the mass reaches '+fmt(sphere.M_solar/1e6,1)+' million solar masses. By assumption the network releases its pressure support. Collapse begins.'],
    ['Horizon','The event horizon begins at the centre after '+fmt(sphere.center_s/3600)+' h. The surface crosses it '+fmt(sphere.surface_s/3600)+' h after free fall begins.'],
    ['Singular limit','As the clock approaches '+fmt(sphere.end_s/3600)+' h, the radius tends to zero and curvature diverges. The classical solution ends.'],
    ['Hypothesis','The mind leaves its original spacetime and grows in an unbounded void. The equations for such a transition are unknown.']
  ];
  function update() {
    const n=Math.floor(treeTime+1e-7);
    const current=nodes.filter(a=>a.level<=n);
    if(focus.length>n)focus='';
    const j=phaseIndex();
    $('phaseName').value=phases[j][0];$('stageText').textContent=phases[j][1];
    $('phase').value=j;$('depth').value=n;
    $('pValue').value=percent(p);$('depthValue').value=n;
    $('address').value=tr('Universe ','Вселенная ')+'0'+(focus?'.'+focus.split('').join('.'):'');
    $('hint').textContent=inside?tr('Drag to orbit','Вращайте мышью'):tr('Drag to orbit · Select a sphere','Вращайте мышью · Выберите сферу');
    $('total').textContent=fmt(current.length);
    $('count').textContent=fmt(current.filter(a=>a.level===n).length);
    $('mean').textContent=fmt((k*p)**n,4);
    $('sn').textContent=percent(survival(k,p,n));
    $('single').textContent=percent(p**n);
    $('infinite').textContent=percent(limit(k,p));
    const outcome=p===1?tr('Every attempt succeeds by assumption.','По условию каждая попытка успешна.'):
      k*p>1?tr('At least one lineage can persist indefinitely.','Есть положительная вероятность, что хотя бы одна линия продолжится без конца.'):
      tr('The tree eventually dies out with probability one.','С вероятностью единица дерево в итоге оборвётся.');
    $('finding').textContent='kp = '+fmt(k*p)+'. '+outcome;
    $('grow').textContent=playing?tr('Pause','Пауза'):tr('Play','Запустить');
    $('again').disabled=!inside&&(p===0||p===1);
    $('again').textContent=inside?tr('Next stage','Дальше'):tr('New sample','Новая выборка');
    $('again').title=(!inside&&$('again').disabled)?tr('For random samples choose 0 < p < 1','Для случайной выборки выберите 0 < p < 1'):'';
    $('controls').hidden=inside;$('interior').hidden=!inside;
    $('whole').setAttribute('aria-pressed',String(!inside));$('within').setAttribute('aria-pressed',String(inside));
    for(const b of $('arity').children)b.setAttribute('aria-pressed',String(+b.textContent===k));
    draw();
  }
  function halt(){
    playing=false;
    treeTime=Math.floor(treeTime);phase=phaseIndex();
    update();
  }
  function frame(now){
    if(!playing)return;
    const dt=Math.min(.09,(now-last)*.001);
    last=now;time+=dt;
    const prev=inside?phaseIndex():Math.floor(treeTime);
    if(inside)phase=Math.min(7,phase+dt/2.6);
    else treeTime=Math.min(5,treeTime+dt/1.9);
    if(inside?phase>=7:treeTime>=5){halt();return;}
    if(prev!==(inside?phaseIndex():Math.floor(treeTime)))update();
    else draw();
    requestAnimationFrame(frame);
  }
  function reset(){
    zoom=1;yaw=.13;pitch=inside?-.05:-.42;draw();
  }
  function view(value,id=focus){
    inside=value;focus=id;phase=0;halt();reset();
  }
  $('whole').onclick=$('back').onclick=()=>view(false);
  $('within').onclick=()=>view(true);
  $('grow').onclick=()=>{
    if(playing){playing=false;update();return;}
    if(inside&&phase===7)phase=0;
    if(!inside && (treeTime===4 || treeTime===5))treeTime=0;
    playing=true;update();last=performance.now();requestAnimationFrame(frame);
  };
  $('again').onclick=()=>{
    if(inside)phase=(phaseIndex()+1)%8;
    else {seed++;layout();}
    halt();
  };
  for(const b of $('arity').children)b.onclick=()=>{k=+b.textContent;focus='';layout();halt();};
  $('depth').oninput=e=>{treeTime=+e.target.value;halt();};
  $('chance').oninput=e=>{p=e.target.value/100;layout();halt();};
  $('phase').oninput=e=>{phase=+e.target.value;halt();};
  function changeZoom(factor){zoom=clamp(zoom*factor,.55,3.9);draw();}
  $('home').onclick=reset;
  $('plus').onclick=()=>changeZoom(1.23);$('minus').onclick=()=>changeZoom(1/1.23);
  let drag=null;
  canvas.onpointerdown=e=>{
    drag={x:e.clientX,y:e.clientY,yaw,pitch};canvas.setPointerCapture(e.pointerId);
  };
  canvas.onpointermove=e=>{
    if(!drag)return;
    yaw=drag.yaw+(e.clientX-drag.x)*.008;
    pitch=clamp(drag.pitch+(e.clientY-drag.y)*.008,-1.54,1.54);draw();
  };
  canvas.onpointercancel=()=>{drag=null;};
  canvas.onpointerup=e=>{
    if(!inside && drag && Math.hypot(e.clientX-drag.x,e.clientY-drag.y)<6){
      const rect=canvas.getBoundingClientRect(),x=e.clientX-rect.left,y=e.clientY-rect.top;
      let distance=Infinity,id=null;
      for(const a of spots) {
        const dist=Math.hypot(a.x-x,a.y-y);
        if(dist<=Math.max(a.s*1.15,11)&&dist<distance){distance=dist;id=a.id;}
      }
      if(id!==null)view(true,id);
    }
    drag=null;
  };
  canvas.onkeydown=e=>{
    const step=.12;
    switch(e.key){
      case 'Home':reset();break;
      case 'ArrowLeft':yaw-=step;break;
      case 'ArrowRight':yaw+=step;break;
      case 'ArrowUp':pitch=clamp(pitch-step,-1.54,1.54);break;
      case 'ArrowDown':pitch=clamp(pitch+step,-1.54,1.54);break;
      case 'Enter':view(!inside);break;
      case '+':changeZoom(1.23);break;
      case '-':changeZoom(1/1.23);break;
      default:return;
    }
    e.preventDefault();draw();
  };
  function resize() {
    const dpr=Math.min(2,devicePixelRatio||1);
    w=canvas.clientWidth;h=canvas.clientHeight;
    canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr);
    ctx.setTransform(dpr,0,0,dpr,0,0);draw();
  }
  function receiver(){
    const point=window.quasarData[+$('sizeQ').value];
    $('tempQ').textContent=fmt(point.equilibrium_K,0)+' K';
    $('delayQ').textContent=point.dt_years<1?fmt(point.dt_s/86400,2)+tr(' d',' сут'):
      fmt(point.dt_years,2)+tr(' yr',' г.');
  }
  $('sizeQ').onchange=receiver;receiver();
  function train(){
    const n=+$('episodes').value;
    $('nLearn').value=n;$('errLearn').textContent=percent(window.generations.learningError(n,.1));
  }
  $('episodes').oninput=train;train();
  layout();resize();update();
  new ResizeObserver(resize).observe(canvas);
})();
