(() => {
  'use strict';
  const $=id=>document.getElementById(id),val=id=>$(id).value;
  const put=(id,s)=>{$(id).textContent=s;};
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const fmt=(x,d=0)=>x.toFixed(d).replace('.',t(',','.')).replace('-','−');
  const data=window.coloursData;
  const green='#8ce5bd',pink='#ff85c6',purple='#b69afa',blue='#87baff',red='#ff727e';
  const colours=[green,purple,pink,blue,red];
  const ticks=(a,d=0)=>a.map(v=>[v,fmt(v,d)]);
  function bounds(r){
    if(r.upper-r.lower<1e-6)return '≈ '+fmt((r.lower+r.upper)/2,5)+' %';
    return fmt(Math.floor(r.lower*1e4)/1e4,4)+'–'+fmt(Math.ceil(r.upper*1e4)/1e4,4)+' %';
  }
  function masking(){
    const m=val('mask'),subset=val('subset');
    const maskData=k=>data.masking.find(r=>r.mask===k&&r.sample===subset);
    const r=maskData(m),basis=String(r.bands).split('').join(' · ');
    put('fitRange',bounds(r));put('basis',basis);
    put('original',bounds(maskData(m.startsWith('shift_')?'shift_raw':'raw')));
    const wide=$('cutsPlot').clientWidth>490;
    const a=tauAxes('cutsPlot',[5000,7000],[0,2],ticks(wide?[5000,5500,6000,6500,7000]:[5000,6000,7000]),
      [[1.5,'A'],[.5,'B']],'Å',29);
    const draw=(mask,y)=>{
      let kept=0;
      for(const r of data.windows.filter(w=>w.mask===mask)){
        const l=r.lo,h=r.hi;
        kept+=h-l;
        a.paint([[l,y-.25],[h,y-.25],[h,y+.25],[l,y+.25]],colours[r.band-1],0);
      }
      return kept;
    };
    draw('raw',1.5);
    put('kept',draw(m,.5)+' Å');
    put('currentMask',$('subset').selectedOptions[0].text+' · '+$('mask').selectedOptions[0].text);
    put('pairMask',$('mask').selectedOptions[0].text);
  }
  function tilt(){
    const rows=data.tilt.filter(r=>r.mask===val('mask')&&r.sample===val('subset')&&
      r.drift===Number(val('drift'))&&r.group===1);
    const host=$('tiltCases');
    host.replaceChildren();
    put('tiltBound',rows.length?'> '+fmt(rows[0].lower,6)+' %':t('Не найдена','Unresolved'));
    if(!rows.length){
      const p=document.createElement('p');
      p.textContent=t('Тройки с доказанным противоречием не найдено.','No contradictory triple found.');host.append(p);return;
    }
    const list=document.createElement('dl');
    list.className='numbers';
    for(const r of rows){
      const div=document.createElement('div'),dt=document.createElement('dt'),dd=document.createElement('dd');
      dt.textContent=data.dates[r.idx]+' · #'+r.idx;
      dd.textContent=String(r.bands).split('').join(' · ');
      div.append(dt,dd);list.append(div);
    }
    const p=document.createElement('p');
    p.className='fine';
    p.textContent=t('У каждой даты указаны номера полос, исключающие её среднее положение.','Each date is paired with the bands that exclude it from the middle position.');
    host.append(list,p);
  }
  function visits(){
    const rows=data.pairs.filter(r=>r.mask===val('mask'));
    const index=Number(val('pairNo'))-1,r=rows[index];
    const h=Math.floor(r.seconds/3600),m=Math.floor(r.seconds/60)%60,s=r.seconds%60;
    const slit=b=>fmt([0,2,3,4.1,5.1,7.6,12.7][b],1)+'″';
    put('pairDate',r.date);
    put('pairTime',[h,m,s].map(x=>String(x).padStart(2,'0')).join(':'));
    put('pairNoOut',(index+1)+' / 8');put('pairBound',bounds(r));
    put('slits',slit(r.aperture1)+' / '+slit(r.aperture2));
    put('airmass',fmt(r.airmass1,2)+' / '+fmt(r.airmass2,2));
    const step=Math.ceil(25*Math.max(...rows.map(x=>x.upper)))/100;
    const a=tauAxes('pairsPlot',[.5,8.5],[0,step*4.3],ticks([1,2,3,4,5,6,7,8]),
      ticks([0,step,2*step,3*step,4*step],2),'',45);
    rows.forEach(({upper:y},i)=>{
      const x=i+1;
      a.paint([[x-.29,0],[x-.29,y],[x+.29,y],[x+.29,0]],index===i?green:purple,0);
    });
    a.dot(index+1,r.upper,'#08080a',6);a.dot(index+1,r.upper,'white',4);
  }
  function render(){masking();tilt();visits();}
  $('mask').addEventListener('input',render);
  $('subset').addEventListener('input',()=>{masking();tilt();});
  $('drift').addEventListener('input',tilt);
  $('pairNo').addEventListener('input',visits);
  addEventListener('resize',render);render();
})();
