'use strict';
function decBounds(percent,tenths){
  // Exact integer comparisons at the threshold in units of 10^-3.
  const a=59*(100-percent)-100*tenths,b=80*percent+100*tenths;
  const status=percent===50?'same':a>3000 && b<3000?'split':'open';
  return {lower:a/1000,upper:b/1000,status};
}
if(typeof module!=='undefined')module.exports={decBounds};
else (()=>{
  const ru=document.documentElement.lang==='ru', $=id=>document.getElementById(id);
  const fmt=(v,n=2)=>v.toFixed(n).replace('.',ru?',':'.').replace('-','−');
  const ticks=(a,n=0)=>a.map(x=>[x,fmt(x,n)]);
  const set=(id,s)=>$(id).textContent=s;
  const mint='#8ce5bd',violet='#bd9aff',pink='#ff85c6',white='#e0e0e3';
  const data=window.energyData, bg=data['dec-background'],field=data['dec-field'];
  const profiles=[0,1].map(bit=>data['dec-profile'].filter(p=>p.bit===bit));
  const old=data['nec-window'].filter(p=>p.kind==='point');
  function band(g,x0,x1,y0,y1,color){
    g.paint([[x0,y0],[x0,y1],[x1,y1],[x1,y0]],color,0);
  }
  function profile(){
    const i=+$('layer').value, a=profiles[0][i].a;
    set('where',fmt(a,6));
    const g=window.tauAxes('record',[.019,.046],[-.2,11],ticks([.02,.03,.04],2),ticks([0,3,6,9]),'a');
    band(g,.034,.036,-.2,11,'#95b6ff36');
    g.marker(a);
    profiles.forEach((rows,j)=>{
      const c=j?violet:mint,v=rows[i].deficit*1e15;
      g.paint(rows.map(p=>[p.a,p.deficit*1e15]),c,2,j?[6,3]:[]);
      g.dot(a,v,c,j?3:5);
      set('record'+j,fmt(v,5));
    });
  }
  function meter(){
    const n=+$('mixture').value,t=+$('uncertainty').value,e=t/10;
    const {lower,upper,status}=decBounds(n,t);
    set('noise',n+'%');set('precision',fmt(e,1));
    set('lower',fmt(lower,3));set('upper',fmt(upper,3));
    set('result',({same:ru?'Входы совпадают':'Identical inputs',open:ru?'Нет гарантии':'Inconclusive',
      split:ru?'Бит различим':'Bit resolved'})[status]);
    $('result').style.color=status==='split'?mint:pink;
    const g=window.tauAxes('threshold',[-2.1,10.1],[0,3],ticks([-2,0,3,6,9]),[[1,'1'],[2,'0']],'Y');
    [1-n/100,n/100].forEach((f,j)=>{
      const c=j?violet:mint,x=5.9*f,y=8*f,r=2-j;
      g.paint([[x-e,r],[y+e,r]],c+'59',26);
      g.paint([[x,r],[y,r]],c,5);g.dot(x,r,c,3);
    });
    g.paint([[3,0],[3,3]],status==='split'?white:pink,1.6,[5,4]);
  }
  function evolution(){
    const i=+$('epoch').value,b=bg[i];
    set('eta',fmt(b.eta,3));set('radius',fmt(b.r,5));
    set('weak',fmt(b.nec,4));set('strong',fmt(b.sec,4));
    $('strong').style.color=b.sec<0?pink:white;
    const g=window.tauAxes('stress',[-1.3,2.6],[-9,3],ticks([-1,0,1,2]),ticks([-8,-4,0,2]),'η');
    band(g,2.31,2.35,-9,3,'#95b6ff65');
    g.paint([[-1.3,0],[2.6,0]],white,1,[4,4]);
    g.marker(b.eta);
    for(const k of ['nec','sec']){
      const c=k==='nec'?mint:pink;
      g.paint(bg.map(p=>[p.eta,p[k]]),c,2,k==='sec'?[6,3]:[]);
      g.dot(b.eta,b[k],c);
    }
  }
  function fluid(){
    const i=+$('phase').value,r=field[i];
    set('clock',fmt(r.eta,3));set('sound',fmt(r.barotropic_cs2,4));
    set('potential',fmt(r.potential,4));
    const g=window.tauAxes('speeds',[-1.3,1.3],[-10,2],ticks([-1,0,1]),ticks([-9,-6,-3,0,1]),'η');
    band(g,-1.3,1.3,0,1,mint+'1c');
    g.paint([[-1.3,0],[1.3,0]],white,1,[4,4]);g.marker(r.eta);
    for(const k of ['canonical_cs2','barotropic_cs2']){
      const c=k==='canonical_cs2'?mint:pink;
      g.paint(field.map(p=>[p.eta,p[k]]),c,2,k==='canonical_cs2'?[6,3]:[]);
      g.dot(r.eta,r[k],c);
    }
  }
  function previous(){
    const i=+$('sample').value,r=old[i];
    set('curvature',fmt(r.h_low,7));
    const gap=p=>(p.gap_lower+p.gap_upper)/2;
    set('delta','≈ '+fmt(gap(r),Math.abs(gap(r))<1e-6?8:6));
    const g=window.tauAxes('windowPlot',[0,.9],[-.26,.75],ticks([0,.3,.6,.9],1),ticks([-.2,0,.3,.6],1),'h',46);
    band(g,0,.5770681,-.26,.75,violet+'23');
    band(g,.796576258,.9,-.26,.75,mint+'2c');
    g.paint([[0,0],[.9,0]],white,1,[4,4]);
    g.paint(old.map(p=>[p.h_low,gap(p)]),white,1.4);
    for(const p of old)g.dot(p.h_low,gap(p),white,2.5);
    g.marker(r.h_low);g.dot(r.h_low,gap(r),gap(r)<0?violet:pink,5);
  }
  const redraw={layer:profile,mixture:meter,uncertainty:meter,epoch:evolution,phase:fluid,sample:previous};
  for(const [id,fn] of Object.entries(redraw))$(id).addEventListener('input',fn);
  const draw=()=>new Set(Object.values(redraw)).forEach(fn=>fn());
  draw();window.addEventListener('resize',draw);
})();
