(() => {
  'use strict';
  const el=id=>document.getElementById(id);
  const put=(id,v)=>{el(id).textContent=v;};
  const t=(ru,en)=>document.documentElement.lang==='ru'?ru:en;
  const fmt=(x,n=2)=>x.toFixed(n).replace('.',t(',','.'));
  const rows=window.receiverData.pickup;
  const green='#8ce5bd',violet='#bd9cff';
  const ticks=(a,n)=>a.map(x=>[x,fmt(x,n)]);
  function frame(id,ymax,ys){
    const xt=(el(id).clientWidth<390?[0,192,384,576]:[0,128,256,384,448,576]).map(j=>[j,fmt(rows[j].s,2)]);
    const g=tauAxes(id,[0,576],[0,ymax],xt,ys,'s',36);
    g.paint([[416,0],[416,ymax],[480,ymax],[480,0]],'#8ce5bd1c',0);
    g.marker(+el('step36').value);
    return g;
  }
  function update(){
    const j=+el('step36').value,p=rows[j],b=+el('biasPick36').value/100,noise=+el('noise36').value/100;
    const margin=r=>2e12*r.read*Math.max(0,r.p-2e-5*b)*Math.max(0,r.d-2e-11*b);
    put('step36Out',fmt(p.s,4));put('node36',j);
    put('w136',fmt(p.write,3));put('w236',fmt(p.read,3));
    put('sign36',j>=416 && j<=480?(+el('bit36').value===1?'+  (1)':'−  (0)'):t('Вне оценки','Out of range'));
    const g=frame('gates36',1.08,ticks([0,.5,1],1));
    for(const [key,c,lo,hi] of [['write',violet,0,192],['read',green,320,576]]){
      g.paint(rows.slice(lo,hi+1).map(r=>[r.j,r[key]]),c,2.3);
      if(j>=lo && j<=hi)g.dot(j,p[key],c,5);
    }
    put('biasPick36Out',Math.round(b*100)+' %');
    put('noise36Out',fmt(noise));
    // Round the one-sided probability bound up, including at exact percent ticks.
    const q2=Number(el('noise36').value)**2;
    put('risk36',fmt(Math.ceil(10000*q2/(10000+q2))/100)+' %');
    put('local36',fmt(margin(p),3));
    put('min512',fmt(9.3044,4));put('min1024',fmt(9.4866,4));
    const m=frame('margin36',16,ticks([0,3,6,9,12,15],0));
    m.paint(rows.map(r=>[r.j,margin(r)]),green,2.1);
    m.paint([[416,9],[480,9]],'#eee',1.6,[4,3]);
    m.dot(j,margin(p),'white',4);
    [96,256,448,576].forEach((n,i)=>el(['write36','wait36','readNow36','stop36'][i]).setAttribute('aria-pressed',String(n===j)));
  }
  function cone(){
    const T=window.receiverData['parent-ends'][0].T,h=1/4096,d=T+.20;
    const lim=x=>1.1895-1.002*(d+x*h);
    const centre=1.18-d-h/8;
    const g=tauAxes('cone36',[20,0],[.201,.215],[[20,'20'],[15,'15'],[10,'10'],[5,'5'],[0,'T']],ticks([.202,.205,.208,.211,.214],3),'s',50);
    g.paint([[20,.201],[20,lim(20)],[0,lim(0)],[0,.201]],'#8ce5bd1c',0);
    g.paint([[20,lim(20)],[0,lim(0)]],green,2);
    g.paint([[20,centre],[0,centre]],violet,1.3,[4,4]);g.dot(1,centre,violet,5);
  }
  for(const id of ['step36','biasPick36','noise36','bit36'])el(id).addEventListener('input',update);
  for(const [id,j] of [['write36',96],['wait36',256],['readNow36',448],['stop36',576]]){
    el(id).addEventListener('click',()=>{el('step36').value=j;update();});
  }
  for(const id of ['gates36','margin36'])el(id).addEventListener('click',e=>{
    el('step36').value=Math.round(576*(e.offsetX-36)/(el(id).clientWidth-80));update();
  });
  addEventListener('resize',()=>{update();cone();});update();cone();
})();
