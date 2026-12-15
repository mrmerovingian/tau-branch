(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const d=window.controlsData;
  const pct=v=>100*Math.expm1(v);
  const group=r=>r.group===$('group').value && r.degree===get('degree');
  const here=r=>group(r)&&r.hour===get('shift');
  const percent=r=>fmt(pct(r.score),5)+' %';
  function field(){
    const a=d.controls.filter(here),q=a[0],rows=d['controls-phase'].filter(here);
    const other=a.slice(1).sort((u,v)=>v.score-u.score)[0];
    put('rank',q.rank+' / 6');put('target',percent(q));put('other',percent(other));
    put('shiftOut',q.hour+t(' ч',' h'));
    const sec=q.i*300+150;
    put('peak',[Math.floor(sec/3600),Math.floor(sec/60)%60,sec%60].map(v=>String(v).padStart(2,'0')).join(':'));
    const top=Math.max(.10,Math.ceil(Math.max(...a.map(v=>pct(v.score)))*50)/50);
    const ax=tauAxes('bars',[-.5,5.5],[0,top],a.map((r,i)=>[i,i?'#'+r.idx:'3C']),ticks([0,top/2,top],2),'',52);
    a.forEach((r,i)=>{
      const v=pct(r.score),col=i?'#888891':green;
      ax.paint([[i-.28,0],[i-.28,v],[i+.28,v],[i+.28,0]],col,0);
    });
    const vals=rows.map(r=>[(r.i+.5)/12,pct(Math.min(r.b46,r.b91)),pct(r.max_other)]);
    const floor=Math.floor(Math.min(...vals.map(r=>Math.min(r[1],r[2])))*10)/10;
    const ph=tauAxes('phaseScan',[0,24],[floor,top],ticks([0,6,12,18,24]),ticks([floor,floor/2,0,top],2),t('ч','h'),55);
    ph.paint(vals.map(r=>[r[0],r[2]]),pink,1.3);ph.paint(vals.map(r=>[r[0],r[1]]),green,1.8);
    ph.marker(sec/3600);ph.dot(sec/3600,pct(q.score),green);
  }
  function recover(){
    const a=d['controls-test'].filter(group),b=d['controls-recovery'].filter(group);
    const i=get('level'),r=b[i],of=n=>n+' / 288';
    put('levelOut',fmt(r.amplitude*100,2)+' %');put('paired',of(a[i].recovered));put('joint',of(r.recovered));
    for(const k of ['above','aligned','accurate'])put(k,r[k]);
    const ax=tauAxes('success',[0,1.04],[0,295],ticks([0,.2,.4,.6,.8,1],1),ticks([0,72,144,216,288]),'%');
    ax.marker(r.amplitude*100);
    for(const [set,col] of [[a,green],[b,purple]]){
      const xy=set.map(v=>[100*v.amplitude,v.recovered]);
      ax.paint(xy,col,1.8);
      xy.forEach(([x,y],j)=>ax.dot(x,y,col,j===i?5:2.8));
    }
  }
  function draw(){field();recover();}
  for(const id of ['group','degree'])$(id).addEventListener('change',draw);
  $('shift').addEventListener('input',field);$('level').addEventListener('input',recover);
  addEventListener('resize',draw);draw();
})();
