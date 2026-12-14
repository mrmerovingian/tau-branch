'use strict';
(() => {
  const d=window.branchData, w=d.branch[0], ru=document.documentElement.lang==='ru';
  const $=id=>document.getElementById(id);
  const fmt=(n,k=2)=>n.toFixed(k).replace('.',ru?',':'.');
  const ticks=(a,k=1)=>a.map(v=>[v,fmt(v,k)]);
  const mint='#8ce5bd', pink='#ff85c6', purple='#bb9aff', white='#ededee', wash='#8ce5bd1b';
  const band=(g,x,y,u,v)=>g.paint([[x,y],[u,y],[u,v],[x,v]],wash,0);
  const set=(id,s)=>$(id).textContent=s;
  const paths=d.flight.map(r=>d['flight-path'].filter(p=>p.bit===r.bit));
  const shells=[-1,1].map(b=>d.shell.filter(p=>p.sign===b && p.A>=4));
  const clocks=d['fixed-clock'].filter(p=>p.quantity.endsWith('_proper'));
  function scan(){
    const rows=d['flight-scan'], r=rows[+$('entry').value];
    set('radius',fmt(r.entry,4));set('arrival',fmt(r.eta_hit,6));
    set('launch',fmt(r.tau_send,8));
    const inside=r.isolated && r.before;
    const status=inside?(ru?'Внутри окна':'Inside the window'):
      r.before?(ru?'До потери связи':'Before contact is lost'):(ru?'За предельным лучом':'Beyond the limiting ray');
    set('where',status);
    $('where').style.color=inside?mint:pink;
    const g=window.tauAxes('scanChart',[2.1,2.2],[1.55,2.03],ticks([2.1,2.15,2.2],2),ticks([1.6,1.7,1.8,1.9,2]),'Rᵢ');
    band(g,2.1,w.start,2.2,w.end);
    for(const y of [w.start,w.end])g.paint([[2.1,y],[2.2,y]],mint,1,[4,3]);
    g.paint(rows.map(p=>[p.entry,p.eta_hit]),white,2);
    g.marker(r.entry);
    g.dot(r.entry,r.eta_hit,inside?mint:pink,5);
    const p=window.tauAxes('pathChart',[-1.04,1.9],[0,1.05],ticks([-1,0,1,1.8]),ticks([0,.5,1]),'η');
    band(p,w.start,0,w.end,1.05);
    p.marker(0);
    p.paint([[w.eta_minus,1],[w.end,0]],pink,1.5,[5,4]);
    paths.forEach((path,i)=>{
      const color=i?purple:mint;
      p.paint(path.map(x=>[x.eta,x.a]),color,2);
      p.dot(d.flight[i].eta_hit,0,color,4);
    });
  }
  function clock(){
    const err=+$('error').value/1000, threshold=3.715;
    const early=clocks[0].upper+err, late=clocks[1].lower-err;
    set('uncertainty',fmt(err,3));set('early',fmt(early,7));set('late',fmt(late,7));
    const ok=early<threshold && threshold<late;
    set('verdict',ok?(ru?'Бит различим':'Bit resolved'):(ru?'Нет гарантии':'Inconclusive'));
    $('verdict').style.color=ok?mint:pink;
    const g=window.tauAxes('clockChart',[3.35,4.25],[0,3],ticks([3.4,3.7,4,4.2]),[[1,'1'],[2,'0']],'t');
    clocks.forEach(({lower,upper},i)=>{
      const c=i?purple:mint;
      g.paint([[lower-err,2-i],[upper+err,2-i]],c+'55',20);
      g.paint([[lower,2-i],[upper,2-i]],c,6);
    });
    g.paint([[threshold,0],[threshold,3]],ok?white:pink,1.5,[5,4]);
  }
  function shell(){
    const i=+$('scale').value, z=shells[0][i];
    set('factor',fmt(z.A));set('eta',fmt(z.eta,5));
    set('minus',fmt(z.shear*1e5,3));set('plus',fmt(shells[1][i].shear*1e5,3));
    const g=window.tauAxes('shellChart',[4,5],[-18,18],ticks([4,4.5,5]),ticks([-15,-8,0,8,15],0),'A₀');
    band(g,4.6,-18,4.8,18);
    g.marker(z.A);
    shells.forEach((lines,j)=>{
      const color=j?mint:purple;
      g.paint(lines.map(x=>[x.A,x.shear*1e5]),color,2);
      g.dot(z.A,lines[i].shear*1e5,color);
    });
  }
  for(const [id,draw] of [['entry',scan],['error',clock],['scale',shell]]){
    $(id).addEventListener('input',draw);
  }
  document.querySelectorAll('button[data-entry]').forEach(b=>b.addEventListener('click',()=>{
    $('entry').value=b.dataset.entry;
    scan();
  }));
  const draw=()=>{scan();clock();shell();};
  window.addEventListener('resize',draw);
  draw();
})();
