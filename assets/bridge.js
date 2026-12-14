(() => {
  'use strict';
  const $=id=>document.getElementById(id),data=window.bridgeData;
  const ru=document.documentElement.lang==='ru';
  const label=(en,russian)=>ru?russian:en;
  const fmt=(x,n=2)=>x.toFixed(n).replace('.',ru?',':'.').replace('-','−');
  const ticks=(xs,n=2)=>xs.map(x=>[x,x?fmt(x,n):'0']);
  const mint='#8ce5bd',violet='#bd9aff',pink='#ff85c6';
  const show=(id,t)=>{$(id).textContent=t;};
  for (const row of data.bridge)$('amplitude').add(new Option(fmt(row.eps),String(row.eps)));
  function signal() {
    const n=+$('epoch').value,s=+$('sign').value,t=n/100;
    const row=data['collar-history'][5*n];
    const pts=data['collar-profile'].filter(r=>r.t===t);
    show('stamp',fmt(t));
    show('reading',fmt(1000*s*row.phi2,3));
    show('bit',n>=25?(s>0?'0':'1'):'—');
    const x=$('signal').clientWidth<410?[-.3,-.2,-.1,0,.1]:[-.3,-.2,-.1,0,.04,.1];
    const g=window.tauAxes('signal',[-.3,.1],[-19,19],ticks(x),ticks([-15,0,15],0),'ζ');
    g.paint([[.035,-19],[.045,-19],[.045,19],[.035,19]],'#ff85c638',0);
    g.marker(0);
    g.paint(pts.map(r=>[r.z,1000*s*r.phi2]),mint,2);
    g.dot(.04,1000*s*row.phi2,pink);
  }
  function geometry(){
    const eps=+$('amplitude').value,d=data.bridge.find(r=>r.eps===eps);
    const rows=data['bridge-core'].filter(r=>r.eps===eps);
    const e=Math.floor(Math.log10(d.r0));
    show('r0',fmt(d.r0/10**e,5)+' × 10⁻'+'⁰¹²³⁴⁵⁶⁷⁸⁹'[-e]);
    show('turn',fmt(d.turn,7));show('cutoff',fmt(d.cutoff_time,8));
    const type=$('trace').value;
    if(type==='v'){
      const g=window.tauAxes('collapsePlot',[0,.05],[-.035,.025],ticks([0,.01,.02,.03,.04,.05]),ticks([-.03,-.01,0,.02]),'τ',51);
      g.paint(rows.filter(r=>r.tau<=.05).map(r=>[r.tau,r.v]),mint,2);
      g.marker(d.turn);g.dot(d.turn,0,pink);
    }else{
      const log=type==='a';
      const g=window.tauAxes('collapsePlot',[0,1.05],log?[0,16]:[0,1.05],ticks([0,.25,.5,.75,1]),log?ticks([0,4,8,12,16],0):ticks([0,.25,.5,.75,1]),'τ',44);
      const pts=rows.map(r=>[r.tau,log?Math.log10(r.angular):r.x]);
      g.paint(pts,log?violet:mint,2);
      g.dot(...pts.at(-1),pink);
    }
  }
  let timer;
  function stop(){
    clearInterval(timer);timer=null;show('run',label('Play','Запустить'));
  }
  function set(n){$('epoch').value=n;signal();}
  $('run').onclick=()=>{
    if(timer){stop();return;}
    if(+$('epoch').value>=25)set(0);
    show('run',label('Pause','Пауза'));
    timer=setInterval(()=>{set(+$('epoch').value+1);if(+$('epoch').value===28)stop();},185);
  };
  $('epoch').oninput=()=>{stop();signal();};
  $('sign').onchange=signal;
  for(const b of document.querySelectorAll('[data-t]'))b.onclick=()=>{stop();set(+b.dataset.t);};
  $('amplitude').onchange=$('trace').onchange=geometry;
  function render(){signal();geometry();}
  addEventListener('resize',render);render();
})();
