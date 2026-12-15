(() => {
  'use strict';
  const el=id=>document.getElementById(id);
  const val=id=>el(id).value;
  const put=(id,s)=>{el(id).textContent=s;};
  const t=(ru,en)=>document.documentElement.lang==='ru'?ru:en;
  const fmt=(x,d=2)=>Number(x).toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(v,d=0)=>v.map(x=>[x,fmt(x,d)]);
  const green='#8ce5bd',violet='#bd9cff',pink='#ff88bf',white='#efeff2';
  function listen(fn,...ids){
    ids.forEach(id=>el(id).addEventListener(el(id).tagName==='SELECT'?'change':'input',fn));
    addEventListener('resize',fn);fn();
  }
  const data=window.epochsData, bands=['g','r'];
  const between=(v,a,b)=>v>=a&&v<=b;
  const tickRange=(lo,hi,n,d)=>ticks(Array.from({length:n+1},(_,i)=>lo+(hi-lo)*i/n),d);
  const pick=(key,name)=>data[key].filter(v=>v.name===name);
  function light(name,year){
    const width=+val('width37');
    const series=pick('epochs',name).filter(d=>d.width===width);
    const anchor=series[0].anchor;
    const baseline=bands.map(b=>series.find(r=>r.band===b&&r.year===0).mag);
    const cloud=pick('epochs-days',name).filter(d=>d.mag!==null).map(d=>({
      x:(d.mjd-anchor)/365.25,y:d.mag-baseline[bands.indexOf(d.band)],b:d.band
    })).filter(d=>between(d.x,-.42,3.42));
    const ys=cloud.map(d=>d.y);
    const low=Math.floor((Math.min(...ys)-.03)*5)/5;
    const high=Math.ceil((Math.max(...ys)+.03)*5)/5;
    const g=tauAxes('lightPlot37',[-.43,3.43],[low,high],ticks([0,1,2,3]),tickRange(low,high,4,2),t('лет','yr'),47);
    const delta=width/365.25;
    for(let i=0;i<=3;i++){
      g.paint([[i-delta,low],[i-delta,high],[i+delta,high],[i+delta,low]],i===year?'#ffffff12':'#ffffff06',0);
    }
    g.paint([[-.43,0],[3.43,0]],'#aaaab2',1,[3,5]);
    g.marker(year);
    for(const pt of cloud)g.dot(pt.x,pt.y,(pt.b==='g'?green:violet)+'77',1.65);
    const current=[];
    bands.forEach((b,i)=>{
      const rows=series.filter(r=>r.band===b);
      const row=rows[year],colour=i?violet:green;
      current.push(row);
      for(const r of rows){
        g.paint([[r.year,r.dlo],[r.year,r.dhi]],colour,2.2);
        for(const v of [r.dlo,r.dhi])g.paint([[r.year-.045,v],[r.year+.045,v]],colour,1.3);
        g.paint([[r.year-delta,r.delta],[r.year+delta,r.delta]],colour,1.6);
        if(r.year===year)g.dot(r.year,r.delta,white,6.5);
        g.dot(r.year,r.delta,colour,r.year===year?4.5:3);
      }
      put(b+'37',fmt(row.delta,3)+' mag');
      put('d'+b+'37',row.good+' / '+row.total);
    });
    put('day37',fmt(current[0].center,2));
    put('range37',t('С учётом пропусков получаем ','Allowing missing days gives ')+current.map(r=>r.band+' ∈ ['+
      fmt(r.dlo,3)+' … '+fmt(r.dhi,3)+']').join(', ')+t(' mag. Эти границы не включают шум измерения.',' mag. These ranges exclude measurement noise.'));
    put('warning37',name==='J1028+2351'?
      t('Первое окно захватывает дни до третьего спектра. Если оставить только даты после него, в окнах ±100 суток за три года изменение r составит 0,044 mag при контрольном сдвиге до 0,054 mag.',
        'The first window includes days before spectrum three. Using only later dates, the three-year r change in ±100-day windows is 0.044 mag against a control shift of up to 0.054 mag.'):
      t('Первое окно целиком позже третьего спектра. Даты относятся к наблюдателю. Промежутки без данных не интерполированы.',
        'The first window follows spectrum three. Times are in the observer frame. Gaps are not interpolated.'));
  }
  function colour(name,year){
    const missing=+val('missing37');
    const rows=pick('epochs-pairs',name),active=rows[year];
    const s=pick('epochs-screen',name).find(d=>d.missing===missing);
    const q=10**(.4*s.error);
    const boxes=rows.map(p=>[(missing?p.glo:p.g)/q,(missing?p.ghi:p.g)*q,
      (missing?p.rlo:p.r)/q,(missing?p.rhi:p.r)*q]);
    const bounds=i=>[Math.floor(10*Math.min(...boxes.map(d=>d[i]))-1)/10,Math.ceil(10*Math.max(...boxes.map(d=>d[i+1]))+1)/10];
    const [a,b]=bounds(0),[c,d]=bounds(2);
    const n=el('colourPlot37').clientWidth<375?2:4;
    const g=tauAxes('colourPlot37',[a,b],[c,d],tickRange(a,b,n,2),tickRange(c,d,4,2),'g',44);
    const line=x=>s.intercept+s.slope*x;
    const x0=Math.max(a,(c-s.intercept)/s.slope),x1=Math.min(b,(d-s.intercept)/s.slope);
    g.paint([[x0,line(x0)],[x1,line(x1)]],green,1.6,[5,4]);
    boxes.forEach(([x,y,l,h],i)=>{
      const box=[[x,l],[x,h],[y,h],[y,l],[x,l]];
      g.paint(box,violet+'1c',0);g.paint(box,violet,1.3);
      g.dot(rows[i].g,rows[i].r,i===year?white:violet,i===year?5:3.5);
    });
    put('yearPair37',year);
    put('pair37',active.good+' / '+active.total);
    put('gap37',fmt(Math.ceil(240*active.maxdt)/10,1));
    put('tolerance37',fmt(s.error,5)+' mag');
    put('fraction37',s.red>0?
      t('По первой и последней эпохам без дополнительной ошибки постоянная часть исходного потока r должна составлять минимум ',
        'With no extra error, the first and last epochs require a constant contribution to the initial r flux of at least ')+fmt(Math.floor(s.red*10000)/100)+' %.':
      t('По двум крайним эпохам положительная нижняя граница постоянной составляющей r не установлена.',
        'The two endpoint epochs give no positive lower bound on a constant r component.'));
  }
  function nights(name){
    const series=val('which37'),gap=+val('gapPick37');
    const [k,sys]=val('sigma37').split(',').map(Number);
    const opts=pick('night-colour',name).filter(r=>r.k===k && r.sys===sys && r.minutes===gap);
    const solution=opts.find(r=>r.series===series);
    const days=new Set(String(solution.excluded??'').split('|').map(Number));
    const fields={target:['g','r','ge','re'],matched:['match_g','match_r','ge','re'],control:['ref_g','ref_r','ref_ge','ref_re']}[series];
    const flux=m=>10**(.4*(20-m));
    const pts=pick('night-colour-pairs',name).filter(r=>!gap||r.dt_min<=gap).map(r=>{
      const [x,y,sx,sy]=fields.map(key=>r[key]);
      return {x:flux(x),y:flux(y),xl:flux(x+sx*k+sys),xh:flux(x-sx*k-sys),
        yl:flux(y+sy*k+sys),yh:flux(y-sy*k-sys),miss:days.has(r.day)};
    });
    const bounds=key=>{
      const lo=Math.min(...pts.map(p=>p[key+'l'])),hi=Math.max(...pts.map(p=>p[key+'h']));
      const pad=.05*(hi-lo);
      return [lo-pad,hi+pad];
    };
    const [a,b]=bounds('x'), [c,d]=bounds('y');
    const g=tauAxes('nightPlot37',[a,b],[c,d],tickRange(a,b,el('nightPlot37').clientWidth>380?4:2,2),tickRange(c,d,4,2),'g',50);
    for(const p of pts){
      const box=[[p.xl,p.yl],[p.xl,p.yh],[p.xh,p.yh],[p.xh,p.yl],[p.xl,p.yl]];
      g.paint(box,p.miss?pink+'a9':green+'28',.75);
      g.dot(p.x,p.y,p.miss?pink:green+'af',p.miss?3.5:1.8);
    }
    const u=Math.max(a,(c-solution.b)/solution.a),v=Math.min(b,(d-solution.b)/solution.a);
    g.paint([[u,solution.a*u+solution.b],[v,solution.a*v+solution.b]],white,1.6);
    put('cover37',solution.covered+' / '+solution.n);
    put('titleNight37',name+' · '+el('which37').selectedOptions[0].textContent);
    for(const [i,s] of ['target','matched','control'].entries()){
      put(['triple37','double37','star37'][i],opts.find(r=>r.series===s).drop);
    }
  }
  function draw(){
    const name=val('target37'),year=+val('epoch37');
    put('epoch37Out',year);light(name,year);colour(name,year);nights(name);
  }
  el('lightPlot37').addEventListener('click',e=>{
    el('epoch37').value=Math.round((e.offsetX-47)/(e.currentTarget.clientWidth-91)*3.86-.43);draw();
  });
  listen(draw,'target37','width37','epoch37','missing37','sigma37','which37','gapPick37');
})();
