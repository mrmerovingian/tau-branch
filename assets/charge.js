(() => {
  'use strict';
  const $=id=>document.getElementById(id),ru=document.documentElement.lang==='ru';
  const set=(id,v)=>{$(id).textContent=v;};
  const fmt=(x,n=2)=>x.toFixed(n).replace('.',ru?',':'.').replace('-','−');
  const ticks=(vs,n)=>vs.map(x=>[x,x===0?'0':fmt(x,n)]);
  const mint='#8ce5bd',pink='#ff85c6';
  function signal(){
    const q=+$('charge').value,sign=+$('sign').value,n=+$('clock').value;
    const rows=window.chargeData['charge-history'].filter(a=>a.q===q);
    const row=rows[n];
    const g=window.tauAxes('wave',[0,.90],[-8.5,8.5],
      ticks([0,.2,.4,.6,.8],1),ticks([-8,-4,0,4,8],0),'t');
    g.paint([[.25,-8.5],[.28,-8.5],[.28,8.5],[.25,8.5]],'#ff85c640',0);
    g.paint(rows.map(a=>[a.t,1000*a.phi2*sign]),mint,2);
    g.marker(row.t);g.dot(row.t,1000*row.phi2*sign,pink);
    set('t',fmt(row.t,3));set('field',fmt(row.phi2*1000*sign,6));set('radius',fmt(row.radius,6));
  }
  function bound(){
    const bt=$('axis').value;
    const g=window.tauAxes('bandPlot',[-.50,.02],[-2.4,.12],
      ticks([-.5,-.4,-.3,-.2,-.1,0],1),ticks([-2,-1.5,-1,-.5,0],1),'b',48);
    g.paint([[-.5,0],[.02,0]],pink,1.5,[4,4]);
    const bands=window.chargeData['charge-band'];
    bands.forEach(a=>{
      const y=a.D_max;
      const selected=bt==='all'||(bt==='narrow'?a.b0===-.5:a.b1===.02);
      g.paint([[a.b0,0],[a.b1,0],[a.b1,y],[a.b0,y]],selected?'#8ce5bd26':'#88889812',0);
      g.paint([[a.b0,y],[a.b1,y]],selected?mint:'#86868e',2.5);
      if(bt!=='all'&&selected)g.dot(bt==='narrow'?a.b0:a.b1,y,mint);
    });
    const v={all:[1.25,1.80],initial:[1.153,1.404],narrow:[.957,1.31]}[bt];
    set('duration','< '+fmt(v[0],3));set('end',bt==='narrow'?fmt(1.2)+' < t < '+fmt(v[1]):'< '+fmt(v[1],3));
  }
  for(const id of ['charge','sign','clock'])$(id).oninput=signal;
  for(const b of document.querySelectorAll('button[data-frame]'))b.onclick=()=>{$('clock').value=b.dataset.frame;signal();};
  $('axis').onchange=bound;
  addEventListener('resize',()=>{signal();bound();});signal();bound();
})();
