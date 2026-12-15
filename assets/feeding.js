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
  const data=window.feedingData;
  const ratio=[.057/.943,.20/.80], phi=(1/9-ratio[0])/(ratio[1]-ratio[0]);
  const colours=[green,violet,pink];
  const selected=()=>data['growth-history'].find(x=>x.case===val('case37')&&x.point==='mid');
  const displayMass=m=>m.toLocaleString(t('ru-RU','en-US'),{maximumSignificantDigits:4});
  // Constant lambda on the hidden interval, then constant L in the visible phase.
  function history(r,mode){
    const m=r.pre_mass, tm=r.t_myr-r.bright_myr;
    const split=mode===0?m-phi*(m-100):100+phi*(m-100);
    const before=mode===0?ratio[0]:ratio[1], after=mode===0?ratio[1]:ratio[0];
    const a=before*Math.log(split/100), b=after*Math.log(m/split), corner=tm*a/(a+b);
    const at=x=>{
      if(x>=tm)return m+(r.mass-m)*Math.min(1,(x-tm)/r.bright_myr);
      if(mode===1)return 100*(m/100)**(x/tm);
      if(x<=corner)return 100*(split/100)**(x/corner);
      return split*(m/split)**((x-corner)/(tm-corner));
    };
    const samples=[0,corner,tm,...Array.from({length:51},(_,i)=>tm+i*r.bright_myr/50)];
    return {at,points:samples.map(x=>[x,Math.log10(at(x))])};
  }
  function past(){
    const r=selected(), time=r.t_myr*val('time37')/1000;
    put('time37Out',fmt(time,1)+t(' млн лет',' Myr'));
    put('years37',displayMass(r.bright_myr*1e6));
    put('phase37',fmt(r.f10*100,r.f10<.001?4:3)+' %');
    const xs=el('historyPlot37').clientWidth<360?[0,200,400]:[0,100,200,300,400,500];
    const g=tauAxes('historyPlot37',[0,r.t_myr],[1.6,10],ticks(xs),ticks([2,4,6,8,10]),t('млн','Myr'),26);
    g.marker(time);
    const pts=colours.map((c,i)=>history(r,i));
    for(const [i,v] of pts.entries())g.paint(v.points,colours[i],i===1?1.6:2,i===1?[4,4]:[]);
    for(const [i,id] of ['small37','fixed37','large37'].entries()){
      const y=Math.log10(pts[i].at(time));put(id,fmt(y,3));g.dot(time,y,colours[i],4.5);
    }
    put('averages37',t('Числа над текстом показывают log₁₀(M / M☉) в выбранный момент. За скрытую фазу среднее отношение светимости к пределу Эддингтона λ в том же порядке равно ',
      'The three values show log₁₀(M / M☉) at the chosen time. Mean luminosities in Eddington units, λ, over the hidden phase in the same order are ')+
      [r.d_min,r.d_flat,r.d_max].map(x=>fmt(x,3)).join(' · ')+'.');
    put('start37',t('При начале видимого эпизода λ ≈ ','At the start of the visible episode λ ≈ ')+fmt(r.lambda_start,3)+
      t('. Из спектра оценена длительность этого эпизода. Более ранние кривые заданы моделью.',
        '. The spectrum constrains this episode’s duration. The earlier tracks are model histories.'));
  }
  function duty(){
    const r=selected(),d=+val('dutyPick37');
    const rows=data['growth-history-duty'].filter(x=>x.case===r.case);
    const g=tauAxes('dutyPlot37',[0,104],[-3,65],ticks([0,25,50,75,100]),ticks([0,20,40,60]),'%',32);
    g.marker(100*d);
    for(const [i,key] of ['variable','constant'].entries()){
      const group=rows.filter(x=>x.mode===key);
      const m=group.find(x=>x.duty===d).super_inf;
      const digits=m<.001?6:3;
      put(i?'const37':'var37',m>0?'> '+fmt(Math.floor(m*100*10**digits)/10**digits,digits)+' %':'0 %');
      for(const row of group){
        if(row.duty===d)g.dot(100*d,100*m,white,6);
        g.dot(row.duty*100,100*row.super_inf,colours[i],row.duty===d?4.5:3.2);
      }
    }
    put('dutyText37',r.name+t('. При выбранной доле времени минимально возможное среднее λ в активный период составляет ',
      '. With this duty limit, the lowest possible mean λ during active times is ')+fmt(r.d_min/d,3)+
      t(' при переменной эффективности и ',' for variable efficiency and ')+fmt(r.d_flat/d,3)+
      t(' при постоянной. В обоих случаях общая эффективность равна 10 %.',' for fixed efficiency. Both use 10% overall efficiency.'));
  }
  el('historyPlot37').addEventListener('click',e=>{
    el('time37').value=Math.round(1000*(e.offsetX-26)/(e.currentTarget.clientWidth-70));past();
  });
  el('dutyPlot37').addEventListener('click',e=>{
    const percent=104*(e.offsetX-32)/(e.currentTarget.clientWidth-76);
    el('dutyPick37').value=[5,10,25,50,75,100].sort((a,b)=>Math.abs(a-percent)-Math.abs(b-percent))[0]/100;
    duty();
  });
  listen(()=>{past();duty();},'case37','time37','dutyPick37');
})();
