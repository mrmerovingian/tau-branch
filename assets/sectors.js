(() => {
  'use strict';
  const $=id=>document.getElementById(id),get=id=>Number($(id).value);
  const put=(id,x)=>{$(id).textContent=x;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';

  const data=window.sectorsData,hours=ticks([0,6,12,18,24]),unit=t('ч','h');
  const percent=x=>fmt(Math.ceil(x*100)/100,2)+' %',hh=x=>String(x).padStart(2,'0');
  function daily(){
    const mask=$('mask').value,i=get('position'),tol=get('error');
    const rows=data['tess-limits'].filter(p=>p.mask===mask);
    const by=s=>rows.filter(p=>p.sector===s),a=by(46),b=by(91);
    const limit=q=>100*((1+tol/100)*q.hi-1),joint=a.map((q,k)=>Math.min(limit(q),limit(b[k])));
    const top=Math.max(...joint),lo=tol-.6;
    put('positionOut',hh(Math.floor(i/12))+':'+hh((i%12)*5));put('global',percent(top));
    put('selected',percent(joint[i]));
    const ok=[a[i],b[i]].every(q=>4*q['within'+tol]>=3*q.pairs);
    put('nullOK',ok?t('Совместимо','Fits'):t('Исключено','Excluded'));
    put('pairs46',a[i].pairs);put('pairs91',b[i].pairs);
    const g=tauAxes('limit24',[0,24],[lo,tol+.12],hours,ticks([lo,lo+.2,lo+.4,tol],1),unit,46);
    const line=arr=>arr.flatMap((v,k)=>[[k/12,v],[(k+1)/12,v]]);
    g.paint(line(a.map(limit)),purple+'a9',1.4);g.paint(line(b.map(limit)),pink+'92',1.2);
    g.paint([[0,top],[24,top]],'#c0c0ca',1,[4,4]);
    g.paint(line(joint),green,2);g.marker((i+.5)/12);g.dot((i+.5)/12,joint[i],'white',4);
    space();
  }
  function space(){
    const sector=get('sector'),all=data.time.filter(r=>r[2]===sector);
    const rows=all.filter(r=>r[3]||$('mask').value==='default');
    const f=rows.map(a=>a[1]).sort((a,b)=>a-b),n=f.length;
    put('frames',n);put('cadence',sector===46?'600':'200');put('median',fmt((f[(n-1)>>1]+f[n>>1])/2,3));
    const high=sector===46;
    const g=tauAxes('tessPlot',[0,26],high?[23.95,25]:[20.2,22.4],ticks([0,5,10,15,20,25]),
       high?ticks([24,24.3,24.6,24.9],1):ticks([20.5,21,21.5,22],1),t('д','d'),54);
    const phase=get('position')*300+150;
    for(const [d,y] of rows){
      const bright=((d%1)*86400-phase+86400)%86400<43200;
      g.dot(d-all[0][0],y,(bright?green:purple)+'85',1.45);
    }
  }
  function sites(){
    const src=data.ground.filter(p=>p[0]===$('source').value);
    const count=name=>src.filter(p=>p[2]===name).length;
    put('caught',count('bright')+' / '+src.length);put('dark',count('dark'));put('edge',count('edge'));
    function bins(ts){
      const a=Array(48).fill(0);for(const v of ts)a[Math.floor(v/1800)%48]++;return a;
    }
    const x=bins(data.ztf),y=bins(src.map(p=>p[1]));
    const max=4*Math.ceil(Math.max(...x,...y)/4);
    const g=tauAxes('sitesPlot',[0,24],[0,max*1.05],hours,ticks([0,max/4,max/2,3*max/4,max]),unit,43);
    g.paint([[3,0],[15,0],[15,max*1.05],[3,max*1.05]],green+'23',0);
    const hist=ns=>ns.flatMap((n,i)=>[[i/2,n],[i/2+.5,n]]);
    for(const [a,col] of [[x,purple],[y,pink]]){
      g.paint([[0,0],...hist(a),[24,0]],col+'1f',0);g.paint(hist(a),col,1.9);
    }
  }
  for(const [id,f] of [['position',daily],['error',daily],['sector',space],['mask',daily],['source',sites]])$(id).addEventListener('input',f);
  function draw(){daily();sites();}
  addEventListener('resize',draw);draw();
})();
