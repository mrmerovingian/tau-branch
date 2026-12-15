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

  const d=window.peersData,meta=d['echo-peers'],group=i=>meta.find(o=>o.id===i).group;
  const label=n=>fmt(n,0), ratio=(n,total)=>n+' / '+total;
  const subset=(key,mode)=>d['peers-'+(mode==='abc'?'abc-':'')+key];
  const rises=mode=>d['peers-rise'].filter(r=>r.mode===mode&&r.sample!=='six');
  const summary=mode=>d['peers-summary'].find(r=>r.mode===mode);
  const scope=(a,b)=>a===b?String(a):a+'–'+b;
  function ranked(id,rows,get,step,digits){
    const data=rows.slice().sort((a,b)=>get(b)-get(a));
    const n=data.length,j=Math.round(n/2);
    const lo=Math.floor(Math.min(0,get(data[n-1]))/step)*step;
    const hi=Math.ceil(Math.max(step,get(data[0]))/step)*step;
    const pad=(hi-lo)*.06;
    const g=tauAxes(id+'Plot',[0,n+1],[lo-pad,hi+pad],ticks([1,j,n]),span(lo,hi,4,digits),'#',48);
    hline(g,0,n+1,0);
    data.forEach((r,i)=>{
      const self=group(r.id)==='target',col=self?pink:green;
      g.paint([[i+1,0],[i+1,get(r)]],col+'77',self?2:1);g.dot(i+1,get(r),col,self?5:2.6);
    });
  }
  function sample(){
    const id='sample44',mode=val('sampleMode44'),s=summary(mode);
    const rows=rises(mode).filter(r=>r.ok),target=rows.find(r=>r.sample==='target');
    ranked(id,rows,r=>100*r.gain,20,0);
    report(id,ratio(s.rank,s.n+1),[pc(target.rise1,2),pc(target.rise2,2),ratio(s.reach,s.n)],
      t('Медиана G в контроле ','Median G in controls ')+pc(s.median,2)+t('. Во все поздние даты оба потока выше ранних медиан у ',
      '. Both fluxes exceed their early medians at every late visit in ')+ratio(s.above,s.n)+
      t(' контрольных ядер. Цель выбрана заранее по интересному поведению. Ранг не определяет значимость.', ' controls. The target was selected for its behaviour. Rank does not measure significance.'));
  }
  function missing(){
    const id='gaps44',mode=val('missingMode44'),s=summary(mode),rows=rises(mode).filter(r=>r.sample==='peer');
    const g=tauAxes(id+'Plot',[0,41],[-101,101],ticks([1,10,20,30,40]),ticks([-100,-50,0,50,100]),'#',45);
    rows.forEach(r=>{
      const x=meta.find(u=>u.id===r.id).rank,col=r.ok?green:violet;
      const low=Math.max(-100,100*r.lo),high=r.hi===null?100:Math.min(100,100*r.hi);
      if(low<=high)g.paint([[x,low],[x,high]],col,2);
      if(r.ok)g.dot(x,100*r.gain,col,2.7);
    });
    hline(g,0,41,100*s.gain,pink);
    report(id,scope(s.guaranteed,s.possible),[ratio(s.early,s.n0),ratio(s.late,s.n1),ratio(scope(s.must_valid,s.may_valid),s.n)],
      mode==='abc'?t('Три из четырёх лидеров раньше не проходили по числу визитов. У четвёртого рост изменился с 6,61 до 23,44 %.',
        'Three of four leaders previously lacked enough visits. The fourth rose from 6.61% to 23.44%.'):
      t('Среди 28 допущенных ядер пропущенные визиты не меняют первое место J0209 при фиксированных измеренных потоках. За пределами этой группы результат неизвестен.',
        'Among 28 retained nuclei missing visits cannot displace J0209 if measured fluxes stay fixed. Outside this group its rank remains uncertain.'));
  }
  function forecast(){
    const id='forecast44',mode=val('fitMode44'),rho=+val('link44');
    const rows=subset('predict',mode).filter(r=>r.r===rho&&group(r.id)!=='six');
    const peer=rows.filter(r=>group(r.id)==='peer'),tar=rows.find(r=>group(r.id)==='target');
    const a=peer.map(r=>r.diff).sort((a,b)=>a-b),n=a.length;
    ranked(id,rows,r=>r.diff,rho===1?2:1,2);
    report(id,ratio(a.filter(x=>x>0).length,n),[fmt(tar.diff,3),fmt((a[(n-1)>>1]+a[n>>1])/2,3),fmt(a.reduce((x,y)=>x+y,0))],
      t('При r = ','At r = ')+fmt(rho,1)+t(' более редкая по модели ошибка среднего встречается у ', ', the mean error has a smaller model probability than J0209 in ')+
      ratio(peer.filter(r=>r.tail<tar.tail).length,n)+t(' контрольных ядер по сравнению с J0209. Порядок зависит от принятой связи.',
        ' controls. The ranking depends on the coupling assumption.'));
  }
  function curves(){
    const id='curve44',mode=val('lightMode44'),rho=+val('rho44'),bandName=val('infra44'),picker=el('object44');
    if(picker.dataset.mode!==mode){
      const previous=+picker.value;
      const options=subset('predict',mode).filter(u=>u.r===1).map(u=>{
        const kind=group(u.id),name=kind==='target'?'J0209 · ':kind==='six'?t('Ранее · ','Prior · '):'';
        return new Option(name+u.id,u.id);
      });
      picker.replaceChildren(...options);picker.dataset.mode=mode;
      picker.value=String(options.some(o=>+o.value===previous)?previous:1716222);
    }
    const i=+picker.value,same=r=>r.id===i&&r.r===rho;
    const r=subset('predict',mode).find(same);
    const rows=subset('curves',mode).filter(u=>same(u)&&u.band===bandName);
    const rise=d['peers-rise'].find(u=>u.id===i&&u.mode===mode);
    const med=bandName==='W1'?rise.first1:rise.first2;
    const hi=Math.max(med,...rows.map(u=>Math.max(u.flux,u.mean+u.sd)))*1.06;
    const lo=Math.min(med,...rows.map(u=>Math.min(u.flux,u.mean-u.sd)))*.93;
    const c=id+'Plot',a=Math.floor(rows[0].mjd/100)*100,b=Math.ceil(rows[rows.length-1].mjd/100)*100;
    const g=tauAxes(c,[a-40,b+40],[lo,hi],span(a,b,small(c)?2:4,0),span(lo,hi,4,hi-lo<.1?3:2),'MJD',52);
    band(g,rows,u=>u.mjd,u=>u.mean-u.sd,u=>u.mean+u.sd,violet);
    hline(g,a-40,b+40,med);
    line(g,rows,u=>u.mjd,u=>u.mean,violet,1);
    for(const u of rows)g.dot(u.mjd,u.flux,green,3.6);
    const extra=group(i)==='six'?t(' В контрольную группу не входит.',' Excluded from the control group.'):'';
    report(id,pc(r.excess,2),[ratio(r.above,r.n),fmt(r.tail,r.tail<.001?6:5),pc(rise.gain,2)],
      'DBID '+i+' · '+t('оптических точек ','optical points ')+r.nopt+' · W1 '+pc(rise.rise1,2)+' · W2 '+pc(rise.rise2,2)+'.'+extra);
  }
  listen(sample,'sampleMode44');listen(missing,'missingMode44');listen(forecast,'link44','fitMode44');
  listen(curves,'object44','rho44','infra44','lightMode44');
})();
