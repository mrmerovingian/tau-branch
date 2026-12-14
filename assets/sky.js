'use strict';
function decodeWord(rows,noise){
  return rows.map(row=>Math.abs(row.phi)<=noise?'?':row.phi>0?'0':'1').join('');
}
function reach(experiment) {
  const A=experiment==='A',center=A?1.1:1.3,eta=A ? .74 : 1.15;
  const limit=1.02*(Math.PI/2-eta+.01),minimum=center-.08-.006;
  return {center,eta,limit,minimum,disjoint:2*limit<minimum};
}
if(typeof module!=='undefined')module.exports={decodeWord,reach};
else (()=>{
  const ru=document.documentElement.lang==='ru', $=id=>document.getElementById(id);
  const fmt=(x,n=3)=>x.toFixed(n).replace('.',ru?',':'.').replace('-','−');
  const set=(id,s)=>$(id).textContent=s;
  const ticks=(a,n=0)=>a.map(x=>[x,fmt(x,n)]);
  const data=window.skyData,mint='#8ce5bd',purple='#bd9aff',pink='#ff85c6',gray='#bdbdc6';
  const groups=data.history.map(([step,scale])=>({scale,rows:data.packet.filter(p=>p[0]===step)}));
  function surface(rows){
    const canvas=$('packet'),ratio=window.devicePixelRatio||1,w=canvas.clientWidth,h=canvas.clientHeight;
    canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);
    const g=canvas.getContext('2d');
    g.setTransform(ratio,0,0,ratio,0,0);
    const R=Math.min(.46*w,.99*h),tilt=.39*h/R;
    const point=(i,j)=>{
      const t=j*Math.PI/40,r=R*rows[i][4]/rows[80][4];
      return [w*.5+r*Math.cos(t),h*.565+r*tilt*Math.sin(t)-rows[i][3]*h*14];
    };
    // Sort radial bands from back to front, occluding the hidden half.
    for(const side of [-1,1]){
      for(let k=0;k<40;k++){
        const i=side<0?80-k*2:k*2, j=i+side*2;
        g.beginPath();
        for(let u=0;u<=40;u++)g.lineTo(...point(i,side*u));
        for(let u=40;u>=0;u--)g.lineTo(...point(j,side*u));
        g.closePath();g.fillStyle='#07080aff';g.fill();
        g.strokeStyle='rgba(200,210,220,.26)';g.lineWidth=.7;
        for(let u=0;u<=40;u+=2){
          g.beginPath();g.moveTo(...point(i,side*u));g.lineTo(...point(j,side*u));g.stroke();
        }
        g.beginPath();
        for(let u=0;u<=40;u++)g.lineTo(...point(j,side*u));
        g.lineWidth=.85;
        g.strokeStyle=rows[j][3]>.009?mint:rows[j][3]>.003?purple:'#63636c';g.stroke();
      }
    }
    const [x,y]=point(0,0);
    g.beginPath();g.arc(x,y,3.3,0,2*Math.PI);g.fillStyle='#fff';g.fill();
  }
  function pulse(){
    const i=+$('epoch').value, {rows,scale}=groups[i];
    set('stamp',fmt(rows[0][1]));set('volume',fmt(scale,5));set('apex',fmt(1000*rows[0][3],4));
    if($('view').value==='3d')surface(rows);
    else{
      const g=window.tauAxes('packet',[0,Math.PI/2],[-1,35],ticks([0,.5,1,1.5],1),ticks([0,10,20,30]),'χ');
      g.paint(rows.map(r=>[r[2],r[3]*1000]),mint,2);
      g.dot(0,rows[0][3]*1000,mint);
    }
  }
  let timer;
  function pause(){
    clearInterval(timer);timer=null;
    set('run',ru?'Запустить':'Play');
  }
  $('run').addEventListener('click',()=>{
    if(timer){pause();return;}
    if(+$('epoch').value>=52)$('epoch').value='0';
    pulse();set('run',ru?'Пауза':'Pause');
    timer=setInterval(()=>{
      $('epoch').value=String(+$('epoch').value+1);pulse();
      if(+$('epoch').value===56)pause();
    },130);
  });
  for(const b of document.querySelectorAll('[data-frame]'))b.addEventListener('click',()=>{
    pause();$('epoch').value=b.dataset.frame;pulse();
  });
  function archive(){
    const word=+$('word').value,err=+$('error').value;
    const rs=data.runs.filter(p=>p.word===word&&p.bits===3&&p.n===5120);
    const ts=data.archive.filter(r=>r[0]===word);
    set('decoded',decodeWord(rs,err/1000));set('limit',fmt(err,0));
    const g=window.tauAxes('bits',[1.49,1.92],[-43,43],ticks([1.5,1.6,1.7,1.8,1.9],1),ticks([-40,-20,0,20,40]),'τ');
    g.paint([[1.49,-err],[1.49,err],[1.92,err],[1.92,-err]],pink+'25',0);
    g.paint(ts.map(p=>[p[1],1000*p[2]]).filter(p=>p[0]>=1.49&&p[0]<=1.92),'#ededf0',1.6);
    rs.forEach((r,i)=>{
      const color=1000*Math.abs(r.phi)<=err?pink:r.phi>0?mint:purple;
      g.marker(r.tau);g.dot(r.tau,1000*r.phi,color,4.5);
      set('pick'+i,fmt(1000*r.phi,3));$('pick'+i).style.color=color;
    });
  }
  function cones(){
    const key=$('case').value,{center,eta,limit,minimum,disjoint}=reach(key),t0=key==='A'?-.36:-.15;
    set('sum',fmt(Math.ceil(2000*limit)/1000));set('separation',fmt(minimum));
    set('joint',disjoint?(ru?'Нет':'None'):(ru?'Есть':'Yes'));
    const g=window.tauAxes('futures',[-.92,2.1],[-.4,Math.PI/2],
      ticks([-.8,0,.8,1.6],1),[[0,'0'],[eta,fmt(eta,2)],[Math.PI/2,'π/2']],'χ',51);
    const end=Math.PI/2;
    g.paint([[center,t0],[0,eta]],gray,1.7,[5,3]);
    g.paint([[center,t0],[center,eta]],purple,1,[3,5]);
    for(const [x,c] of [[0,mint],[center,purple]]){
      const pts=[[x-end+eta,end],[x,eta],[x+end-eta,end]];
      g.paint(pts,c+'47',0);g.paint(pts,c,1.7);g.dot(x,eta,c,4);
    }
    g.dot(center,t0,purple,3);
    if(!disjoint)g.dot(center/2,eta+center/2,'#fff');
  }
  function tail(){
    const n=+$('grid').value,late=data.late.filter(p=>p.epsilon===.08);
    const g=window.tauAxes('residual',[0,2],[-15,15],[[0,'2560'],[1,'5120'],[2,'10240']],ticks([-12,-6,0,6,12]),'n',42);
    g.paint([[0,0],[2,0]],gray,1);
    for(const bit of [0,1]){
      const c=bit?purple:mint,v=late.filter(p=>p.bit===bit);
      const a=data.tail.find(r=>r.target==='finite' && r.term===(bit?'minus':'plus'));
      const y=500*(a.lower+a.upper);
      g.paint([[0,y],[2,y]],c,1,[4,4]);
      g.paint(v.map((p,i)=>[i,1000*p.coefficient]),c,1.8);
      v.forEach((r,i)=>g.dot(i,1000*r.coefficient,c,r.n===n?5:2.6));
      set('tail'+bit,fmt(v.find(r=>r.n===n).coefficient*1000,4));
    }
    set('agreement',n===2560?(ru?'Противоположный':'Opposite'):(ru?'Совпадает':'Matches'));
    $('agreement').style.color=n===2560?pink:mint;
  }
  const actions={epoch:pulse,view:pulse,word:archive,error:archive,case:cones,grid:tail};
  $('epoch').addEventListener('input',pause);
  for(const [id,fn] of Object.entries(actions))$(id).addEventListener('input',fn);
  const draw=()=>new Set(Object.values(actions)).forEach(fn=>fn());
  draw();window.addEventListener('resize',draw);
})();
