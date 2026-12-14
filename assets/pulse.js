'use strict';
function bounds(impurity,error){
  const lower=1.67*(1-impurity)-error, upper=2.83*impurity+error;
  const status=impurity===.5?'same':(lower>.95 && upper<.95?'split':'open');
  return {lower,upper,status};
}
if(typeof module!=='undefined')module.exports={bounds};
else (()=>{
  const ru=document.documentElement.lang==='ru', $=id=>document.getElementById(id);
  const fmt=(v,k=2)=>v.toFixed(k).replace('.',ru?',':'.');
  const ticks=(a,k=0)=>a.map(v=>[v,fmt(v,k)]);
  const data=window.pulseData;
  const colors=['#8ce5bd','#bd9aff'],pink='#ff85c6',white='#dddddf';
  const profiles=[0,1].map(bit=>data['pulse-profile'].filter(p=>p.bit===bit));
  const densities=[0,5e-13,1e-12].map(m=>data['pulse-density'].filter(p=>p.mass===m));
  const set=(key,text)=>$(key).textContent=text;
  function profile(){
    const i=+$('layer').value,x=profiles[0][i].a;
    set('where',fmt(x,6));
    const g=window.tauAxes('absorption',[.019,.05],[0,105],ticks([.02,.03,.04,.05],2),ticks([0,50,100]),'a');
    g.paint([[.034,0],[.034,105],[.036,105],[.036,0]],'#95b6ff32',0);
    g.marker(x);
    profiles.forEach((p,j)=>{
      g.paint(p.map(row=>[row.a,100*row.fraction]),colors[j],2,j?[6,3]:[]);
      g.dot(x,p[i].fraction*100,colors[j],j?3:5);
      set('curve'+j,fmt(p[i].kappa_tan*1e9,4));
    });
  }
  function measure(){
    const imp=+$('mixture').value/100,err=+$('uncertainty').value/100;
    const {lower,upper,status}=bounds(imp,err);
    set('noise',fmt(100*imp,0)+'%');set('precision',fmt(err));
    set('bound0',fmt(lower,4));set('bound1',fmt(upper,4));
    set('result',({split:ru?'Бит различим':'Bit resolved',same:ru?'Входы совпадают':'Identical inputs',
      open:ru?'Нет гарантии':'Inconclusive'})[status]);
    $('result').style.color=status==='split'?colors[0]:pink;
    const g=window.tauAxes('readout',[-.55,3.45],[0,3],ticks([0,1,2,3]),[[1,'1'],[2,'0']],'10⁹ K');
    [1-imp,imp].forEach((f,i)=>{
      const x=1.67*f,y=2.83*f,t=2-i;
      g.paint([[x-err,t],[y+err,t]],colors[i]+'55',24);
      g.paint([[x,t],[y,t]],colors[i],6);g.dot(x,t,colors[i],3);
    });
    g.paint([[.95,0],[.95,3]],status==='split'?white:pink,1.5,[5,4]);
  }
  function density(){
    const j=+$('dose').value, i=+$('pulseTime').value;
    const rows=densities[j],r=rows[i];
    const g=window.tauAxes('matter',[-4,4],[-1.25,4.2],ticks([-4,-2,0,2,4]),ticks([-1,0,2,4]),'10⁷ t');
    g.paint([[-4,-1.25],[-4,0],[4,0],[4,-1.25]],pink+'14',0);
    g.paint([[-4,0],[4,0]],pink,1,[3,3]);
    g.paint(densities[0].map(p=>[p.t*1e7,p.rho*1e12]),'#adadb8',1.6,[5,4]);
    g.paint(rows.map(p=>[p.t*1e7,p.rho*1e12]),colors[0],2);
    g.marker(r.t*1e7);g.dot(r.t*1e7,r.rho*1e12,r.rho<0?pink:colors[0]);
    set('instant',fmt(r.t*1e7));set('rho',fmt(r.rho*1e12,6));
    $('rho').style.color=r.rho<0?pink:colors[0];
  }
  function geometry(){
    const choice=$('initial').value;
    const rows=data[choice].filter(r=>r.n===4&&r.noise===0);
    const curved=choice==='positive';
    const rho=curved?rows[0].rho_surface_t0:rows[0].rho_min_radius;
    set('sign',fmt(rho*(curved?1e5:1e12),5)+(curved?' × 10⁻⁵':' × 10⁻¹²'));
    $('sign').style.color=curved?colors[0]:pink;
    set('signLabel',curved?(ru?'Плотность при t = 0':'Density at t = 0'):(ru?'Плотность при минимуме радиуса':'Density at minimum radius'));
    const g=window.tauAxes('comparison',[0,2.55],[0,3],ticks([0,.5,1,1.5,2],1),[[1,'1'],[2,'0']],'10⁹ Δ𝒦',30);
    for(const r of rows){
      const y=2-r.bit;
      const signal=1e9*(curved?r.contrast:r.signal);
      g.paint([[0,y],[signal,y]],colors[r.bit]+'55',14);
      g.dot(signal,y,colors[r.bit],5);
      set('sample'+r.bit,fmt(signal,6));
    }
  }
  for(const [key,plot] of Object.entries({layer:profile,mixture:measure,uncertainty:measure,dose:density,pulseTime:density,initial:geometry})){
    $(key).addEventListener('input',plot);
  }
  const draw=()=>{profile();measure();density();geometry();};
  window.addEventListener('resize',draw);draw();
})();
