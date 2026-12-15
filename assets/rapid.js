(() => {
  'use strict';
  const $=id=>document.getElementById(id),val=id=>$(id).value;
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const put=(id,x)=>{$(id).textContent=x;};
  const fmt=(n,k=0)=>n.toFixed(k).replace('.',t(',','.')).replace('-','−');
  const ticks=(xs,k=0)=>xs.map(x=>[x,fmt(x,k)]);
  const data=window.rapidData;
  const event=data.rapid.find(r=>r.expid1===188731609 && r.expid2===188731706);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa',blue='#87baff';
  const target=data['rapid-frames'].find(r=>r.target);
  function field(){
    const wide=val('fieldScale')==='chip';
    const points=wide?data['rapid-chip']:data['rapid-frames'].filter(p=>!p.target);
    const delta=p=>wide?p.dm:p.psf_dm;
    const x=wide?[0,3072]:[2020,3120],y=wide?[0,3080]:[1830,2930];
    const a=tauAxes('chipPlot',x,y,ticks(wide?[0,1536,3072]:[2100,2550,3000]),ticks(wide?[0,770,1540,2310,3080]:[1850,2100,2350,2600,2850]),'x',43);
    for(const p of points)a.dot(p.x,p.y,(delta(p)>0?pink:blue)+'dd',Math.min(7,(wide?1.5:3)+Math.abs(delta(p))*30));
    a.dot(target.x,target.y,'white',8);a.dot(target.x,target.y,'#050507',6);a.dot(target.x,target.y,pink,4);
    put('rawChange','+ '+fmt(event.dm,5));
    put('corrected',fmt(event.residual,4)+' ± '+fmt(event.sigma,4));
    put('objects',points.length);put('dimmed',points.filter(r=>delta(r)>0).length);
    put('dt',fmt(event.seconds,3)+t(' с',' s'));
  }
  function pairs(){
    const key=val('correction')==='raw'?'z_raw':'z';
    const xs=$('pairsPlot').clientWidth<460?[60,600,6000]:[40,200,1000,5000,20000];
    const a=tauAxes('pairsPlot',[1.52,4.37],[0,5],xs.map(x=>[Math.log10(x),x]),ticks([0,1,2,3,4,5]),t('с','s'));
    a.paint([[1.52,3],[4.37,3]],'#aaaaad',1,[5,4]);
    for(const r of data.rapid)a.dot(Math.log10(r.seconds),r[key],(r.band==='g'?green:pink)+'94',2);
    a.dot(Math.log10(event.seconds),event[key],'white',5);
    put('maxZ',fmt(Math.max(...data.rapid.map(r=>r[key])),3)+' σ');
    put('outliers',data.rapid.filter(r=>r[key]>3).length+' / '+data.rapid.length);
  }
  function drift(){
    const items=data.gradient.filter(r=>r.mmag===Number(val('budget')));
    const p=items.find(r=>r.first===event.first && r.second===event.second);
    const ok=items.filter(r=>r.status==='compatible').length,bad=items.filter(r=>r.status==='change').length;
    put('accept',ok);put('reject',bad);put('fail',items.length-ok-bad);
    put('canStay',p.status==='compatible'?t('Ноль допустим','Zero allowed'):t('Сбой контроля','Controls fail'));
    const levels=[10,15,20,25,30,40,50];
    const a=tauAxes('windowPlot',[-.126,.11],[0,7],ticks([-.1,0,.1],1),levels.map((x,i)=>[6.5-i,fmt(x/1000,3)]),'mag',52);
    a.marker(0);
    levels.forEach((m,i)=>{
      const r=data.gradient.find(r=>r.first===p.first && r.second===p.second && r.mmag===m);
      const y=6.5-i;
      if(r.mmag===p.mmag)a.paint([[-.126,y-.46],[.11,y-.46],[.11,y+.46],[-.126,y+.46]],purple+'29',0);
      if(r.lo===null)return;
      a.paint([[r.lo,y],[r.hi,y]],green+(p.mmag===m?'ff':'80'),p.mmag===m?4:2);
      a.dot(r.lo,y,green,3);a.dot(r.hi,y,green,3);
    });
  }
  function nights(){
    const mag=val('weight')==='mag',r=val('filter')==='r';
    const g=sample=>data['night-plane'].filter(x=>x.band===val('filter')&&x.unit===val('weight')&&x.sample===sample);
    const control=g('controls'),all=g('all');
    const m=arr=>Math.max(...arr.map(r=>r.radius));
    const show=x=>fmt(x,mag?6:4)+(mag?' mag':'');
    put('controlsOnly',show(m(control)));put('withTarget',show(m(all)));
    const unit=mag?(r ? .01 : .005):(r ? .5 : .3),nt=mag?(r?3:4):5;
    const a=tauAxes('nightPlot',[0,all.length+1],[0,unit*nt],ticks([1,50,100,all.length]),
      ticks(Array.from({length:nt+1},(_,i)=>i*unit),mag?3:1),'',54);
    a.paint([[0,m(control)],[all.length+1,m(control)]],'#aaaab3',1,[4,3]);
    all.forEach((p,i)=>{
      const z=control[i].radius;
      a.paint([[i+1,z],[i+1,p.radius]],purple,1.5);
      a.dot(i+1,z,'#88888f',2);
      a.dot(i+1,p.radius,p.radius>m(control)?pink:green,2.3);
    });
  }
  function render(){field();pairs();drift();nights();}
  for(const s of document.querySelectorAll('select'))s.addEventListener('change',render);
  addEventListener('resize',render);render();
})();
