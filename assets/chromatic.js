(() => {
  'use strict';
  const $=id=>document.getElementById(id), t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const put=(id,s)=>{$(id).textContent=s;};
  const fmt=(x,d)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const {chromatic:rows,'stokes-spectra':spectra}=window.chromaticData;
  const green='#8ce5bd',pink='#ff85c6',violet='#b69afa';
  const tests=['e05','e10','e20','e30','e50','r1','r2','r3'];
  const pp=t(' п.п.',' pp');
  const intensity=new Map(window.chromaticData['stokes-flux'].map(r=>[r.idx,r]));
  // Decimal bounds proved in tests/check_mixture.py, in percent.
  const limits={slit:[1.9367223927,1.9367223928],all:[2.5241370682,2.5241370683],
                march:[.3072787872,.309761]};
  let terms,epochs;
  function chooseFlux(){
    const key=$('fluxGroup').value;
    const factors=window.chromaticData.mixture.filter(r=>r.sample===key);
    terms=factors.filter(r=>r.kind==='band');
    epochs=factors.filter(r=>r.kind==='epoch');
    $('fluxIndex').max=epochs.length;
    $('fluxIndex').value=1+epochs.findIndex(r=>r.idx===({slit:129,all:143,march:59})[key]);
    showFlux();
  }
  function showFlux(){
    const key=$('fluxGroup').value, [lower,upper]=limits[key];
    const n=Number($('fluxIndex').value),budget=Number($('fluxError').value)/1000;
    const w=epochs[n-1],point=intensity.get(w.idx);
    const err=terms.map(b=>100*((b.first*w.first+b.second*w.second)/point['I'+b.idx]-1));
    const band=Number($('fluxBand').value),observed=point['I'+(band+1)];
    put('measured',fmt(observed,5));put('estimate',fmt(observed*(1+err[band]/100),5));
    put('difference',fmt(err[band],5)+' %');
    put('fluxDate',point.date);put('fluxId','#'+w.idx);
    put('fluxIndexOut',n+' / '+epochs.length);
    put('resMax',fmt(Math.max(...err.map(Math.abs)),5)+' %');
    put('radius',key==='march'?fmt(.3072,4)+'–'+fmt(.3098,4)+' %':'≈ '+fmt(lower,5)+' %');
    put('fluxErrorOut',fmt(budget,3)+' %');
    put('fluxFit',budget<=lower?t('Исключены','Excluded'):budget>=upper?
        t('Совместимы','Compatible'):t('Не решено','Unresolved'));
    const bound=Math.max(.5,Math.ceil(2*Math.max(upper,budget))/2);
    const a=tauAxes('fluxPlot',[.5,5.5],[-bound*1.12,bound*1.12],
      [1,2,3,4,5].map(v=>[v,v]),[-bound,0,bound].map(v=>[v,fmt(v,1)]),'',44);
    err.forEach((v,i)=>{
      const x=i+1,h=.245;
      if(i===band)a.marker(x);
      a.paint([[x-h,0],[x+h,0],[x+h,v],[x-h,v]],v<0?pink:green,0);
    });
    for(const y of [-budget,budget])a.paint([[.5,y],[5.5,y]],'#dddde3',1.2,[4,4]);
  }
  $('fluxGroup').addEventListener('input',chooseFlux);
  for(const id of ['fluxIndex','fluxError','fluxBand'])$(id).addEventListener('input',showFlux);
  addEventListener('resize',showFlux);chooseFlux();
  function showPair(){
    const index=Number($('pair').value);
    const block=spectra.slice((index-1)*6,index*6),all=block[5];
    put('pairOut',index+' / 387');put('obsDate',all.date);
    put('obsId','#'+all.idx);put('obsTime',all.ut);
    const high=100*Math.max(...block.flatMap(r=>[Math.abs(r.q),Math.abs(r.u)]));
    const b=Math.ceil(high*5+.15)/5;
    const wide=$('bandsPlot').clientWidth>485;
    const x=wide?[5000,5500,5800,6200,6500,7000]:[5000,6000,7000];
    const a=tauAxes('bandsPlot',[5000,7000],[-b,b],x.map(p=>[p,p]),[-b,-b/2,0,b/2,b].map(i=>[i,fmt(i,1)]),'Å',45);
    for(const [key,col] of [['q',green],['u',pink]]){
      const y=100*all[key];put(key+'All',fmt(y,4)+' %');
      a.paint([[5000,y],[7000,y]],col,1,[3,5]);
      for(const r of block.slice(0,5)){
        const v=100*r[key];
        a.paint([[r.lo+12,v],[r.hi-12,v]],col,2);
        a.dot((r.lo+r.hi)/2,v,col,3);
      }
    }
  }
  function order(){
    const r=rows.find(r=>r.axis===$('axis').value && r.sample===$('group').value);
    const key=$('budget').value,index=tests.indexOf(key),n=r[key];
    put('outliers',n?'≥ '+n+' / '+r.n:'0 / '+r.n);
    put('need',fmt(r.tolerance,6)+pp);put('nObs',r.n);
    put('orderStatus',n?t('Невозможен','Impossible'):t('Найден','Found'));
    const step=Math.max(1,Math.ceil(Math.max(...tests.map(k=>r[k]))/4));
    const labels=tests.map((k,i)=>[i,i<5?fmt(Number(k.slice(1))/100,2).replace(/^0/,''):k.slice(1)+'s']);
    const a=tauAxes('orderPlot',[-.5,7.5],[-.08*step,4.3*step],labels,[0,1,2,3,4].map(j=>[step*j,step*j]),'',32);
    tests.forEach((k,i)=>{
      const v=r[k],w=.30,colour=i<5?green:violet;
      a.paint([[i-w,0],[i-w,v],[i+w,v],[i+w,0]],colour,0);
      a.paint([[i-w,v],[i+w,v]],colour,1.5);
    });
    a.dot(index,n,'#08080a',6);a.dot(index,n,'#fff',4);
  }
  $('pair').addEventListener('input',showPair);
  for(const id of ['group','axis','budget'])$(id).addEventListener('input',order);
  addEventListener('resize',()=>{showPair();order();});showPair();order();
})();
