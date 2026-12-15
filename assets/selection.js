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
  const report=(id,x,nums,caption)=>{
    put(id+'Value',x);put(id+'Note',caption);
    nums.forEach((n,i)=>put(id+'N'+i,n));
  };
  const span=(a,b,n,d=1)=>ticks(Array.from({length:n+1},(_,i)=>a+i*(b-a)/n),d);
  const small=id=>el(id).clientWidth<460;
  const pc=(x,d=1)=>fmt(100*x,d)+' %';
  const days=t(' сут',' d');
  const hline=(g,a,b,y,c=white)=>g.paint([[a,y],[b,y]],c,1,[4,4]);

  const line=(g,rows,x,y,col,w=2)=>g.paint(rows.map(r=>[x(r),y(r)]),col,w);
  const band=(g,rows,x,lo,hi,col)=>{
    const bottom=rows.map(r=>[x(r),lo(r)]),top=rows.map(r=>[x(r),hi(r)]);
    g.paint([...bottom,...top.slice().reverse()],col+'24',0);
    g.paint(bottom,col,2);g.paint(top,col,1);
  };
  const exp=x=>x.toExponential(2).replace('.',t(',','.')).replace('e+','e').replace('e-','e−');
  const pretty=x=>x>=1000||x<.001?exp(x):fmt(x,3);

  const d=window.selectionData,main=1716222,other=25819;
  const f=d['peers-forced-rise'],obs=d['peers-forced'].filter(r=>r.use);
  const ratio=(a,b)=>a+' / '+b;
  const colour=i=>i===main?pink:i===other?violet:green;
  const keys=[main,other,2024309,249227,4136284];
  const ids=[...new Set([...keys,...f.map(u=>u.id)])];
  for(const id of ['obj45','fitObj45']){
    el(id).replaceChildren(...ids.map(i=>new Option(i===main?'J0209 · '+i:String(i),i)));
  }
  function forced(){
    const id='forced45',method=val('method45'),pre=method==='plain'?'':method+'_';
    const key=pre+'gain',up=pre+'above',rows=f.slice().sort((a,b)=>b[key]-a[key]);
    const tar=f.find(u=>u.id===main),ctrl=f.filter(u=>u.id!==main);
    const reach=ctrl.filter(u=>u[key]>=tar[key]);
    const lo=method==='season'?-120:-60;
    const g=tauAxes(id+'Plot',[0,42],[lo,40],ticks([1,10,20,30,41]),ticks(lo===-120?[-120,-80,-40,0,40]:[-60,-40,-20,0,20,40]),'#',44);
    hline(g,0,42,0);
    rows.forEach((u,i)=>{
      const v=100*u[key],c=colour(u.id);
      g.paint([[i+1,0],[i+1,v]],c+'99',1.3);
      g.dot(i+1,v,c,u.id===main||u.id===other?5:2.6);
    });
    report(id,ratio(reach.length,40),[pc(tar[key],2),pc(f.find(u=>u.id===other)[key],2),ratio(ctrl.filter(u=>u[up]).length,40)],
      t('Оба условия одновременно выполняют ','Controls meeting both conditions ')+ratio(reach.filter(u=>u[up]).length,40)+
      t('. У J0209 все поздние значения выше своих ранних медиан при каждом способе обработки.',
        '. For J0209 all late points exceed their early medians in every reduction.'));
  }
  function signed(){
    const id='signed45',mode=val('cut45');
    const rows=(mode==='primary'?d['peers-rise'].filter(u=>u.mode==='primary'):d['peers-signed-rise'].filter(u=>u.kind===mode))
      .filter(u=>u.sample!=='six'&&u.gain!==null);
    const r=rows.find(u=>u.id===main),ctrl=rows.filter(u=>u.id!==main),n=ctrl.length;
    const T=100*r.gain;
    const g=tauAxes(id+'Plot',[-40,50],[-40,80],ticks([-40,-20,0,20,40]),ticks([-40,-20,0,20,40,60,80]),'W1',42);
    g.paint([[T,80],[T,T],[50,T]],white,1,[4,4]);
    for(const u of rows.slice().reverse())g.dot(100*u.rise1,100*u.rise2,colour(u.id),u.id===main||u.id===other?5:3);
    report(id,ratio(1+ctrl.filter(u=>u.gain>r.gain).length,n+1),[pc(r.gain,2),ratio(ctrl.filter(u=>u.gain>=r.gain).length,n),ratio(ctrl.filter(u=>u.above).length,n)],
      mode==='all'?t('Объект 25819 выделен фиолетовым. В W2 он вырос на 70 %. Все поздние измерения в двух полосах выше ранних медиан.',
      'Violet marks 25819. Its W2 rose by 70%. All late values in both bands exceed the early medians.'):
      t('12 ядер не прошли по числу визитов. Возврат слабых потоков в те же даты не возвращает эти ядра.',
      'Twelve nuclei lacked enough visits. Restoring weak fluxes on those dates alone cannot restore these nuclei.'));
  }
  const datePlot=(id,a,b,y,xt)=>{
    const low=Math.min(...y),high=Math.max(...y),pad=(high-low)*.12;
    const lo=low-pad,hi=high+pad;
    return tauAxes(id+'Plot',[a,b],[lo,hi],ticks(xt),span(lo,hi,4,hi-lo<.1?3:2),'MJD',51);
  };
  function visits(){
    const id='visits45',i=+val('obj45'),b=val('band45'),j=b.slice(-1);
    const rows=obs.filter(r=>r.id===i&&r.band===b);
    const v=d['peers-signed-visits'].filter(r=>r.id===i);
    const u=f.find(r=>r.id===i),narrow=small(id+'Plot');
    const g=datePlot(id,56400,60750,[...rows.flatMap(r=>[r.flux,r.group_flux]),...v.map(q=>q['w'+j])],
      narrow?[56700,58600,60400]:[56700,57600,58500,59400,60400]);
    g.marker(58847);
    const x=r=>r.mjd;
    line(g,rows,x,r=>r.group_flux,violet,1.7);
    line(g,rows,x,r=>r.flux,green,1.4);
    for(const r of rows)g.dot(r.mjd,r.flux,green,2.8);
    for(const r of v)g.dot(r.mjd,r['w'+j],pink,2.6);
    report(id,pc(u['rise'+j],2),[u.early,u.late,pc(u['group'+j],2)],
      t('Число компонент в 6″ с учётом цели — ','Components within 6″ including the target ')+u.components+
      t('. Сумма содержит и свет соседей. Это проверка чувствительности, а не вычитание фона.',
        '. The sum includes light from neighbours. It tests sensitivity to source separation.'));
  }
  function median(a){
    a.sort((x,y)=>x-y);
    return (a[(a.length-1)>>1]+a[a.length>>1])/2;
  }
  function robust(){
    const id='robust45',i=+val('objErr45'),m=+val('split45'),k=+val('error45')/100;
    const bound=d['peers-forced-tolerance'].find(r=>r.id===i&&r.split===m);
    const gap=(j,c)=>Math.min(...(m?[0,1]:[0]).map(s=>{
      const subset=obs.filter(r=>r.id===i&&r.band==='W'+j&&(!m||r.season===s));
      return Math.min(...subset.filter(u=>u.late).map(u=>u.flux-c*u.err))-
        median(subset.filter(u=>!u.late).map(u=>u.flux+c*u.err));
    }));
    put('error45Out',fmt(k));
    const rows=Array.from({length:61},(_,n)=>({k:n/20,a:gap(1,n/20),b:gap(2,n/20)}));
    const y=rows.flatMap(u=>[u.a,u.b]),lo=Math.min(...y,0),hi=Math.max(...y,0),e=(hi-lo)*.07;
    const g=tauAxes(id+'Plot',[0,3],[lo-e,hi+e],span(0,3,3,0),span(lo,hi,4,3),'k',57);
    hline(g,0,3,0);line(g,rows,u=>u.k,u=>u.a,green);line(g,rows,u=>u.k,u=>u.b,violet);
    const a=gap(1,k),b=gap(2,k);
    g.marker(k);g.dot(k,a,green);g.dot(k,b,violet);
    report(id,Math.min(a,b)>0?t('Да','Yes'):t('Нет','No'),[fmt(bound.low,5),fmt(a,5),fmt(b,5)],
      t('Отрицательный запас допускает хотя бы одну перестановку в пределах заданных ошибок. Это не доказывает, что рост отсутствовал.',
        'A negative margin allows at least one reversal within the selected errors. It cannot rule out an actual rise.'));
  }
  function prediction(){
    const id='predict45',i=+val('fitObj45'),m=val('model45'),b=val('fitBand45');
    const q=d['peers-season'].filter(u=>u.r===1&&u.mode===m),r=q.find(u=>u.id===i);
    const rows=d['peers-season-curves'].filter(u=>u.id===i&&u.mode===m&&u.band===b);
    const g=datePlot(id,58800,60750,rows.flatMap(u=>[u.flux,u.mean+u.sd,u.mean-u.sd]),
      small(id+'Plot')?[59000,59700,60400]:[59000,59500,60000,60500]);
    band(g,rows,u=>u.mjd,u=>u.mean-u.sd,u=>u.mean+u.sd,violet);
    line(g,rows,u=>u.mjd,u=>u.mean,violet,1.4);
    rows.forEach(u=>g.dot(u.mjd,u.flux,green));
    report(id,pc(r.excess,2),[ratio(r.above,r.late*2),fmt(r.diff,3),r.tail<.001?exp(r.tail):fmt(r.tail,4)],
      t('У контролей хвост меньше 0,05 в ','Control tails below 0.05 occur in ')+ratio(q.filter(u=>u.id!==main&&u.tail<.05).length,40)+
      t(' случаях. Прогнозные вероятности требуют независимой калибровки.',' cases. Predictive probabilities need independent calibration.'));
  }
  listen(forced,'method45');listen(signed,'cut45');listen(visits,'obj45','band45');
  listen(robust,'objErr45','split45','error45');listen(prediction,'fitObj45','model45','fitBand45');
})();
