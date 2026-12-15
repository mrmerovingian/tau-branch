(() => {
  'use strict';
  const $=id=>document.getElementById(id),val=id=>$(id).value;
  const put=(id,s)=>{$(id).textContent=s;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const ticks=(a,d=0)=>a.map(v=>[v,fmt(v,d)]);
  const data=window.calibrationData;
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa';
  const groups=data.calibration.filter(r=>r.mask==='raw'&&r.sample.startsWith('run-')).map(r=>{
    const rows=data.standards.filter(d=>!d.flag&&['run',d.run,d.telescope,d.aperture].join('-')===r.sample);
    const first=rows[0];
    const label=[first.run,first.telescope,fmt(first.slit_arcsec,1)+'″'].join(' · ');
    $('run').add(new Option(label,r.sample));
    return {id:r.sample,first};
  });
  $('run').value='run-62-Kuiper-5';

  function compare(){
    const rows=data.calibration.filter(r=>r.mask===val('windows'));
    const runs=rows.filter(r=>r.sample.startsWith('run-'));
    const separate={lower:Math.max(...runs.map(r=>r.lower)),upper:Math.max(...runs.map(r=>r.upper))};
    const sample=k=>rows.find(r=>r.sample===k);
    const bound=r=>r.upper-r.lower<1e-6?'≈ '+fmt((r.upper+r.lower)/2,5)+' %':
      fmt(Math.floor(r.lower*1e4)/1e4,4)+'–'+fmt(Math.ceil(r.upper*1e4)/1e4,4)+' %';
    put('fixed',bound(sample(val('pool'))));put('perGroup',bound(separate));
    const list=['clean','slit','Bok','Kuiper','split'];
    const labels=[t('Все','All'),t('Щель','Slit'),'Bok','Kuiper',t('Серии','Runs')];
    const a=tauAxes('fitPlot',[0,2.7],[0,5],ticks([0,1,2]),labels.map((v,i)=>[4.5-i,v]),'%',64);
    list.forEach((key,i)=>{
      const p=i===4?separate:sample(key), y=4.5-i, active=key===val('pool');
      a.paint([[0,y],[p.lower,y]],green+(active?'ff':'80'),active?7:4);
      a.paint([[p.lower,y],[p.upper,y]],pink,2);
      a.dot(p.upper,y,pink,4);
    });
  }
  function series(){
    const cases=data.moments.filter(r=>r.mask===val('windows')&&r.drift===Number(val('drift'))&&r.sample.startsWith('run-'));
    const g=groups.find(r=>r.id===val('run')), current=cases.find(r=>r.sample===g.id);
    const a=tauAxes('groupsPlot',[0,51],[0,.125],ticks([1,10,20,30,40,50]),ticks([0,.04,.08,.12],2),'',46);
    groups.forEach((group,i)=>{
      const q=cases.find(r=>r.sample===group.id);
      const color=group===g?pink:purple;
      if(q.lower>0)a.paint([[i+1,0],[i+1,q.lower]],color,2);
      if(group===g){a.marker(i+1);a.dot(i+1,q.lower,pink,4);}
      else if(q.lower>0)a.dot(i+1,q.lower,purple,2);
    });
    put('count',cases.filter(r=>r.lower>0).length+' / '+cases.length);
    put('bound',current.lower>0?'> '+fmt(current.lower,6)+' %':'—');
    put('exposures',current.epochs?current.epochs.split(' ').join(' · '):'—');
    put('firstDate',g.first.date);
    put('weather',g.first.run===62?t('В первые часы 19 и 21 июня 2014 года отмечены облака. Точность калибровки на уровне порога не подтверждена.','Clouds were reported early on 19 and 21 June 2014. Calibration at the indicated precision has not been established.'):
      g.first.run===8?t('В этой группе воздушная масса достигает 1,84. Пропускание атмосферы могло меняться.','Airmass reached 1.84 in this group. Atmospheric transmission may have varied.'):
      t('Номера экспозиций задают тройку, на которой доказана граница. Фактическая ошибка неизвестна.','Exposure IDs identify the triple supporting the bound. The actual error remains unknown.'));
  }
  function stars(){
    const records=data['standards-control'].filter(r=>r.star===val('star'));
    put('nstar',records.length);put('nflux','0');
    function median(xs){
      xs.sort((a,b)=>a-b);
      return (xs[Math.floor(xs.length/2)]+xs[Math.floor((xs.length-1)/2)])/2;
    }
    const cycles=[2,3,4,5,6,7,8,9];
    const points=k=>cycles.map(c=>[c,100*median(records.filter(r=>r.cycle===c).map(r=>r[k]))]);
    const q=points('q'),u=points('u');
    const step=Math.ceil(100*Math.max(...q.concat(u).map(r=>Math.abs(r[1])))/2)/100;
    const a=tauAxes('starsPlot',[2,9],[-2*step,2*step],ticks(cycles),ticks([-2*step,-step,0,step,2*step],2),'%',55);
    for(const [line,color] of [[q,green],[u,purple]]){
      a.paint(line,color,2);
      for(const [x,y] of line)a.dot(x,y,color);
    }
  }
  function render(){compare();series();stars();}
  for(const el of document.querySelectorAll('select'))el.addEventListener('change',render);
  addEventListener('resize',render);render();
})();
