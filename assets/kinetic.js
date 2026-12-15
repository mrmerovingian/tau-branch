(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const rows=window.kineticData.kinetic,core=window.kineticData['kinetic-core'];
  const [a,d]=window.kineticData.mesh;
  function beam(){
    const n=2**get('cells'),b=get('phase')/40;
    const q=rows.find(v=>v.n===n && v.b===b);
    put('phaseOut',fmt(100*(b+.5),1)+' %');put('cellsOut',n);
    put('energy',fmt(-q.energy,5));put('optK',fmt(q.K,6));
    put('poly',fmt(q.polygon,5));put('gap',fmt(q.energy-q.polygon,5));
    const z=d.map((p,i)=>1/(a[i]*(q.X+p)));
    const pts=d.map((p,i)=>[z[0]+(1/(q.X+p)-1/(q.X+d[0]))/q.K,z[i]]);
    const end=pts.at(-1)[0]+z.at(-1)/(40*q.K*q.X);
    const addEnds=x=>[[0,0],...x,[end,0]];
    const axis=tauAxes('optics',[0,Math.ceil(end)],[0,30],ticks([0,25,50,75,100]),ticks([0,10,20,30]),'s');
    const nodes=pts.filter((p,i)=>i%(32/n)===0);
    axis.paint(addEnds(pts),'#efeff1',2.2);
    axis.paint(addEnds(nodes),green,1.5,[4,3]);
    nodes.forEach(([x,y])=>axis.dot(x,y,green,n>8?2:3.5));
  }
  // Simpson integration of the normal density on [0,S], S <= 4.
  function probability(S){
    const f=x=>Math.exp(-.5*x*x);
    let w=1+f(S);
    for(let i=1;i<128;i++)w+=(2+2*(i%2))*f(i*S/128);
    return 50+100*w*S/(384*Math.sqrt(2*Math.PI));
  }
  function detector(){
    const s=get('strength'),n=get('doublings'),f=u=>probability(s/2**u);
    put('strengthOut',fmt(s,1));put('doublingsOut',n);
    put('accuracy',fmt(f(n),3)+' %');put('snr',fmt(s/2**n,5));
    put('threshold',fmt(1.645,3));put('chance','50 %');
    const axis=tauAxes('noise',[0,10],[50,100],ticks([0,2,4,6,8,10]),ticks([50,60,70,80,90,100]),'n');
    axis.paint([[0,95],[10,95]],pink,1,[4,4]);
    axis.paint(Array.from({length:201},(_,i)=>[i/20,f(i/20)]),green,2);
    axis.marker(n);axis.dot(n,f(n),green);
  }
  function matter(){
    const r=core[get('moment')];
    put('momentOut',fmt(r.t,4));put('speed',fmt(Math.sqrt(r.c2),2)+' c');
    put('hubble',fmt(r.H,3));put('coefD',fmt(r.D,6));put('coefN',fmt(r.N,6));
    const axis=tauAxes('history',[-4.06,1.6],[-4,4],ticks([-4,-3,-2,-1,0,1]),
        [[-4,'10⁻⁴'],[-2,'10⁻²'],[0,'1'],[2,'10²'],[4,'10⁴']],'t',48);
    axis.marker(r.t);
    for(const [k,col] of [['D',green],['N',purple]]){
      axis.paint(core.map(q=>[q.t,Math.log10(q[k])]),col,1.9);
      axis.dot(r.t,Math.log10(r[k]),col);
    }
  }
  for(const [id,fn] of [['phase',beam],['cells',beam],['strength',detector],['doublings',detector],['moment',matter]])$(id).addEventListener('input',fn);
  function draw(){beam();detector();matter();}
  addEventListener('resize',draw);draw();
})();
