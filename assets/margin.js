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

  const d=window.marginData;
  const exp=x=>x.toExponential(2).replace('.',t(',','.')).replace('e+','e').replace('e-','e−');
  const line=(g,rows,x,y,col)=>g.paint(rows.map(r=>[x(r),y(r)]),col,2);
  const logn=r=>Math.log10(r.n);
  function finite(){
    const id='finite43',c=id+'Plot',rows=d['comoving-finite'];
    const r=rows[+val('x43')-96];
    put('x43Out',fmt(r.x,5));
    const g=tauAxes(c,[.375,.91],[0,8],ticks([.4,.55,.7,.85],2),span(0,8,4,0),'X');
    line(g,rows,q=>q.x,q=>q.contrast*1e9,violet);
    g.marker(r.x);g.dot(r.x,r.contrast*1e9,white);
    report(id,fmt(r.contrast*1e9,3)+' × 10⁻⁹',[r.base,'±1/32','0'],
      t('При заданных допусках разность с учётом знака бита больше N × 10⁻¹² A b μ³. Во всей полосе z < 1,324 × 10⁻⁶ A/b. Суммарная энергия одинакова для двух знаков.',
      'Under the stated tolerances the signed difference exceeds N × 10⁻¹² A b μ³. Throughout the band z < 1.324 × 10⁻⁶ A/b. Total energy is identical for both signs.'));
  }
  function counts(){
    const id='counts43',c=id+'Plot';
    const rows=d['comoving-counts'].filter(q=>q.x===29/32&&q.err===+val('error43')&&q.bias===+val('gain43'));
    const r=rows[+val('amp43')];
    put('amp43Out','k = '+r.k);
    const g=tauAxes(c,[0,12],[10,45],span(0,12,4,0),ticks([10,20,30,40]),'k');
    const stamps=rows.map(q=>[q.k,Math.log10(q.lower)]),upper=rows.map(q=>[q.k,Math.log10(q.pairs)]);
    g.paint([...stamps,...upper.slice().reverse()],'#202024',0);
    g.paint(stamps,pink,2);g.paint(upper,green,2);g.marker(r.k);
    g.dot(r.k,Math.log10(r.lower),pink);g.dot(r.k,Math.log10(r.pairs),green);
    report(id,exp(r.lower),[exp(r.optimal),exp(r.direct),exp(r.pairs)],
      t('Ниже графика даны достаточные оценки. Оптимальное квантовое измерение требует известного контраста. Прямой счёт требует калибровки. В паре одна проба сигнала и одна опоры. Целые границы приведены в CSV.',
      'Below the graph are sufficient counts. Optimal quantum measurement requires known contrast. Direct counting requires calibration. Each pair uses one signal and one reference sample. CSV gives integer bounds.'));
  }
  function lineage(){
    const id='lineage43',c=id+'Plot',rows=d['lineage-channel'].filter(q=>q.d===+val('snr43'));
    const r=rows[+val('n43')-1];
    put('n43Out',r.n);
    const g=tauAxes(c,[0,6],[0,8.5],span(0,6,3,0),span(0,8,4,0),'');
    line(g,rows,logn,q=>Math.log10(q.reads),green);
    g.marker(logn(r));g.dot(logn(r),Math.log10(r.reads),white);
    const step=r.extra?r.r+'–'+(r.r+1):String(r.r);
    report(id,String(r.reads),[pc(r.single,3),pc(r.success,3),step],
      t('При одном чтении меньше точность ', 'With one fewer reading accuracy is ')+pc(r.before,4)+
      t('. Для амплитуды, равной доказанному нижнему пределу, это минимальный бюджет. При более сильном сигнале может хватить меньшего числа.',
      '. This is the minimum budget for a signal at the proven lower bound. A stronger signal may need fewer readings.'));
  }
  function tree(){
    const id='tree43',c=id+'Plot',rows=d['lineage-channel-tree'].filter(q=>q.alpha===+val('alpha43'));
    const r=rows[+val('generation43')-1];
    put('generation43Out',r.n);
    const g=tauAxes(c,[0,6],[49,101],span(0,6,3,0),span(50,100,5,0),'');
    const upper=rows.map(q=>[logn(q),100*q.full_hi]),lower=rows.map(q=>[logn(q),100*q.full_lo]);
    g.paint([...lower,...upper.slice().reverse()],'#173328',0);
    g.paint(upper,green,1);g.paint(lower,green,2);
    line(g,rows,logn,q=>100*q.selected,pink);
    g.marker(logn(r));g.dot(logn(r),100*r.selected,pink);g.dot(logn(r),100*r.full_lo,green);
    report(id,pc(Math.floor(r.full_lo*1e4)/1e4,2),[pc(r.selected,3),pc(Math.ceil(r.full_hi*1e4)/1e4,2),pc(r.survival,2)],
      r.alpha===1?t('При α = 1 даже совместная точность стремится к 50 %. Выживание дерева само по себе информации не гарантирует.',
      'At α = 1 even joint accuracy tends to 50%. Tree survival alone does not preserve information.'):
      t('При α = 2 в пределе совместная точность не ниже 75 %. У отдельного потомка она стремится к 50 %, даже если известно, что он существует.',
      'At α = 2 joint accuracy is at least 75% in the limit. Accuracy for one descendant tends to 50%, even given its existence.'));
  }
  listen(finite,'x43');listen(counts,'amp43','gain43','error43');
  listen(lineage,'n43','snr43');listen(tree,'generation43','alpha43');
})();
