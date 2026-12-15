(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const data=window.pixelsData,info=data['aperture-image'],inj=data['aperture-test'];
  const perc=(x,d=2)=>fmt(x*100,d)+' %';
  function image(){
    const s=get('sector'),r=get('radius'),rows=info.filter(p=>p.sector===s&&p.radius===r);
    const n=$('cutout'),w=n.clientWidth,h=n.clientHeight,dpr=window.devicePixelRatio||1;
    n.width=Math.round(w*dpr);n.height=Math.round(h*dpr);
    const c=n.getContext('2d');
    c.setTransform(dpr,0,0,dpr,0,0);
    const m=Math.min(w-10,h-10)/11,X=(w-11*m)/2,Y=(h-11*m)/2;
    const f=rows.map(p=>p.median).sort((a,b)=>a-b),lo=f[0],hi=f.at(-1);
    c.save();c.beginPath();c.rect(X,Y,11*m,11*m);c.clip();
    for(const p of rows){
      const grey=Math.round(14+241*Math.asinh(15*(p.median-lo)/(hi-lo))/Math.asinh(15));
      c.fillStyle='rgb('+[grey,grey,grey].join(',')+')';
      c.fillRect(X+p.ix*m,Y+(10-p.iy)*m,m+.4,m+.4);
    }
    c.translate(X+(rows[0].x+.5)*m,Y+(10.5-rows[0].y)*m);
    for(const rad of [3.5,5,r]){
      c.lineWidth=rad===r?2.2:1.5;c.strokeStyle=rad===r?green:purple;
      c.beginPath();c.arc(0,0,rad*m,0,2*Math.PI);c.stroke();
    }
    c.strokeStyle='black';c.lineWidth=1.5;c.beginPath();
    c.moveTo(-5,0);c.lineTo(5,0);c.moveTo(0,-5);c.lineTo(0,5);c.stroke();c.restore();
    const opts=data.aperture.filter(p=>p.radius===r);
    const lim=Math.max(...Array.from({length:288},(_,i)=>Math.min(...opts.filter(p=>p.i===i).map(p=>p.upper))));
    put('contrast','≤ '+perc(Math.ceil(1e5*(1.01*lim-1))/1e5,3));
    put('frames',s===46?'2 589':'5 648');put('cadence',(s===46?600:200)+t(' с',' s'));
    put('peak',fmt(hi,1));
  }
  function recovery(){
    const r=get('radius'),w=get('fwhm'),rows=inj.filter(p=>p.radius===r&&p.fwhm===w);
    const p=rows[get('amount')],pos=q=>Math.log10(100*q.amplitude);
    put('amountOut',perc(p.amplitude,1));put('hits',p.recovered+' / 288');
    put('size',fmt(r,1));put('g46',fmt(p.gain46,3));put('g91',fmt(p.gain91,3));
    const axis=tauAxes('recovery',[pos(rows[0]),1],[0,288],
        rows.map(q=>[pos(q),fmt(q.amplitude*100,q.amplitude<.01?1:0)]),ticks([0,72,144,216,288]),'%');
    axis.paint(rows.map(q=>[pos(q),q.recovered]),green,2);
    rows.forEach(q=>axis.dot(pos(q),q.recovered,q===p?pink:green,q===p?5:3));
  }
  function transfer(){
    const s=get('direction'),r=get('radius'),h=get('hour');
    const arr=data['aperture-phase'].filter(p=>p.radius===r && p.degree===get('degree'));
    const a='fit'+s,b=s===46?'to91':'to46',q=arr[h];
    put('hourOut',h+t(' ч',' h'));put('first',perc(q[a],3));put('held',perc(q[b],3));
    put('radiusUsed',fmt(r,1));put('positive',arr.filter(p=>p.to46>0&&p.to91>0).length+' / 24');
    const vmax=Math.ceil(1000*Math.max(...arr.flatMap(p=>[Math.abs(p[a]),Math.abs(p[b])])))/10;
    const axis=tauAxes('phaseChart',[0,23],[-vmax,vmax],ticks([0,6,12,18,23]),
       ticks([-vmax,-vmax/2,0,vmax/2,vmax],2),t('ч','h'),50);
    axis.paint([[0,0],[23,0]],'#888894');axis.marker(h);
    for(const [field,col] of [[a,purple],[b,green]]){
      axis.paint(arr.map(p=>[p.hour,p[field]*100]),col,1.8);
      axis.dot(h,q[field]*100,col);
    }
  }
  function draw(){image();recovery();transfer();}
  for(const [id,f] of [['sector',image],['radius',draw],['fwhm',recovery],['amount',recovery],
         ['direction',transfer],['degree',transfer],['hour',transfer]])$(id).addEventListener('input',f);
  addEventListener('resize',draw);draw();
})();
