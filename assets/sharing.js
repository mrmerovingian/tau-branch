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
  const pc=(x,d=1)=>fmt(100*x,d)+' %';
  const hline=(g,a,b,y,c=white)=>g.paint([[a,y],[b,y]],c,1,[4,4]);

  const line=(g,rows,x,y,col,w=2)=>g.paint(rows.map(r=>[x(r),y(r)]),col,w);
  const exp=x=>x.toExponential(2).replace('.',t(',','.')).replace('e+','e').replace('e-','e−');


  const d=window.sharingData,lg=Math.log10;
  const int=x=>x<1e9?String(x).replace(/\B(?=(\d{3})+(?!\d))/g,' '):exp(x);
  const grid=ticks([50,60,70,80,90,100]);
  const pct=(x,p=3)=>x===1||x===.5?pc(x,0):x*100>=100-.5*10**(-p)?'≈ 100 %':pc(x,p);
  function shares(){
    const id='shares46',pctIn=+val('trans46'),n=+val('count46');
    el('thresh46').max=n;
    const k=+val('thresh46');
    put('thresh46Out',k+' / '+n);
    const pub=val('seed46')==='public';
    const src=d['sharing-front'].filter(r=>r.pct===pctIn&&r.n===n&&r.t<=n).reverse();
    const rows=pub?src.map(r=>({...r,pe:src[0].pe})):src;
    const v=rows[k-1],g=tauAxes(id+'Plot',[1,n],[48,102],ticks(n<=7?rows.map(r=>r.t):[1,Math.round(n/4),Math.round(n/2),Math.round(3*n/4),n]),grid,'t');
    for(const y of [51,95])hline(g,1,n,y);
    g.marker(k);
    for(const [col,c] of [['pe',pink],['pr',green]]){
      line(g,rows,r=>r.t,r=>100*r[col],c);
      if(n<=15)for(const r of rows)g.dot(r.t,100*r[col],c,2.2);
      g.dot(k,v[col]*100,c,4);
    }
    const success=2*v.pr-1;
    const safe=k*2>n||pctIn===100;
    report(id,pct(v.pr),[pct(v.pe),pct(success),pct(1-success)],
      pub?t('Зная случайные коэффициенты, можно раскрыть бит по одной доле. Вторая сторона получает шанс чтения при потере любого кванта.','Knowing the random coefficients makes a single share sufficient. The other observer can read the bit if any quantum is lost.'):
      safe?t('Когда получатель собрал нужные доли, у второго наблюдателя их заведомо меньше порога. На таких попытках его точность ровно 50 %.','When the receiver gets enough shares, the other observer is below threshold. Conditional on those successes the other observer is exactly at chance.'):
      t('Возможен исход, при котором оба выхода содержат достаточно долей. В этом случае бит читается с обеих сторон.','Both outputs can have enough shares at once. In that event both observers can read the bit.'));
  }
  function limits(){
    const id='limit46',a=+val('eff46'),n=+val('stock46');
    put('stock46Out',n);
    const h=d['sharing-limits'].find(r=>r.pct===a);
    const rows=d.sharing.filter(r=>r.pct===a&&r.n<=40);
    const r=rows[n-1],valid=rows.filter(v=>v.pe!==null);
    const g=tauAxes(id+'Plot',[1,40],[49,98],ticks([1,10,20,30,40]),ticks([51,60,70,80,90]),'N');
    hline(g,1,40,51,green);
    line(g,valid,v=>v.n,v=>100*v.pe,pink);
    g.marker(n);
    for(const v of valid)g.dot(v.n,100*v.pe,pink,v.n===n?4:1.7);
    const text=r.pe===null?t('Получателю недоступны 95 % даже при открытой передаче.','Even public transmission cannot reach 95% for the receiver.'):
      r.pe<=.51?t('Оба условия достижимы. Расчёт не ограничивает число мод и не учитывает энергию их подготовки.','Both conditions can be met. Mode count and preparation energy are unrestricted.'):
      t('При выбранном числе квантов второй наблюдатель неизбежно превышает 51 %.','With this quantum count the second observer necessarily exceeds 51%.');
    report(id,h?int(h.n):t('Нет','None'),[r.pe===null?'—':pct(r.pe,4),pct(r.maxp),pc((1+a/100)/2,1)],text);
  }
  function outer(){
    const id='outer46',rows=d['outer-read'],r=rows[+val('noise46')];
    put('noise46Out',fmt(r.r,4));
    const g=tauAxes(id+'Plot',[0,2],[48,102],ticks([0,.5,1,1.5,2],1),grid,'σ/m',43);
    g.marker(r.r);hline(g,0,2,95);
    for(const [key,c] of [['normal',violet],['robust',green]]){
      line(g,rows,q=>q.r,q=>100*q[key],c);
      g.dot(r.r,100*r[key],c);
    }
    report(id,pct(r.robust,2),[pct(r.normal,2),r.r?exp(r.sigma_A):'0','95 %'],t(
      'При σ/m ≤ 1/3 гарантия достигает 95 %. С увеличением шума этот вывод ослабевает. Внешний след относится к компенсирующей оболочке исходной записи.',
      'The guarantee reaches 95% for σ/m ≤ 1/3 and weakens as noise increases. The exterior trace comes from the compensating shell of the original signal.'));
  }
  function packet(){
    const id='packet46',rows=d['packet-access'],r=rows[+val('place46')];
    put('place46Out',fmt(r.x,5));
    const g=tauAxes(id+'Plot',[.375,.90625],[1,4.2],ticks([.4,.55,.7,.85],2),ticks([1,2,3,4]),'X');
    line(g,rows,v=>v.x,v=>v.squeezed/1e6,violet);
    g.marker(r.x);g.dot(r.x,r.squeezed/1e6,violet);
    report(id,int(r.squeezed),[exp(r.mmin),exp(r.vacuum),exp(r.linear)],t(
      'Два последних числа — достаточные коэффициенты при 1/A без сжатия. Первое относится к идеальному измерению, второе учитывает шум линейного прибора.',
      'The last two entries multiply 1/A without squeezing. The first assumes ideal readout. The second includes noise from the linear meter.'));
  }
  function tree(){
    const id='tree46',n=+val('depth46'),env=val('env46')==='shared';
    const rows=d['lineage-erasure'],r=rows[n-1],rate=(v,key)=>100*(.5+.5*(key==='line'?v.line:
      env?(v['env_'+key+'_lo']+v['env_'+key+'_hi'])/2:v['iid_'+key]));
    put('depth46Out',n);
    const g=tauAxes(id+'Plot',[1,64],[48,102],ticks([1,16,32,48,64]),grid,'n');
    g.marker(n);
    for(const [name,col] of [['all',green],['local',violet],['line',pink]]){
      line(g,rows,v=>v.n,v=>rate(v,name),col);
      g.dot(n,rate(r,name),col);
    }
    report(id,pc(rate(r,'local')/100,2),[pc(rate(r,'all')/100,2),pc(rate(r,'line')/100,2),
      r.mean_local>100?int(Math.round(r.mean_local)):fmt(r.mean_local,2)],
      env?t('При плотности ½ + p на [0, 1] в пределе центр угадывает в 50 % случаев. По всем ячейкам точность стремится к 86,805 %. График показывает середины численных интервалов.','With density ½ + p on [0, 1], the centre tends to 50% accuracy. All cells together tend to about 86.805%. Curves use numerical interval midpoints.'):
      t('При независимых потерях и постоянном пропускании 7/12 обе схемы сохраняют преимущество над случайным ответом.','With independent losses and constant transmission 7/12 both receivers retain an advantage over guessing.'));
  }
  function cost(){
    const id='cost46',rows=d['lineage-erasure-cost'].filter(v=>v.target===+val('acc46'));
    const r=rows[+val('steps46')];
    put('steps46Out',int(r.n));
    const g=tauAxes(id+'Plot',[0,4],[0,10],[[0,'1'],[1,'10'],[2,'10²'],[3,'10³'],[4,'10⁴']],[[0,'1'],[2,'10²'],[4,'10⁴'],[6,'10⁶'],[8,'10⁸'],[10,'10¹⁰']],'n',46);
    g.marker(lg(r.n));
    for(const [key,c] of [['iid',green],['env',pink]]){
      line(g,rows,v=>lg(v.n),v=>lg(v[key]),c);
      g.dot(lg(r.n),lg(r[key]),c);
    }
    report(id,int(r.env),[int(r.iid),fmt(r.env/r.iid,2)+'×',pc(r.env4,2)],t(
      'Последняя величина — точность при четырёх попытках на каждом шаге в общей среде. При фиксированной цели запас растёт как n², при независимых потерях — как n ln n.',
      'The last value is accuracy for four attempts per step in the shared environment. For fixed accuracy the reserve grows as n² under shared loss and as n ln n under independent losses.'));
  }
  listen(shares,'trans46','count46','thresh46','seed46');
  listen(outer,'noise46');
  listen(limits,'eff46','stock46');
  listen(packet,'place46');
  listen(tree,'env46','depth46');
  listen(cost,'steps46','acc46');
})();
