'use strict';
const studyModel={
  metric:(r,s)=>1-2.13/r+2.13/r**(s+1),
  normal:(x,mean,sigma)=>Math.exp(-.5*((x-mean)/sigma)**2)/(Math.sqrt(2*Math.PI)*sigma),
  reading(row,mode){
    if(mode==='fixed')return [row.mean_fixed,row.tv_fixed,row.p_fixed];
    if(mode==='square')return [row.mean,row.tv_square,row.p_square];
    return [row.mean,row.tv,row.p];
  },
  light:(row,sun)=>row.model_2p226kpc_mJy*sun
};
if(typeof module!=='undefined')module.exports=studyModel;
if(typeof document!=='undefined') (()=>{
  const $=id=>document.getElementById(id);
  const put=(id,v)=>$(id).textContent=v;
  const chosen=name=>document.querySelector(`input[name="${name}"]:checked`).value;
  const data=window.studies,mint='#8ce5bd',pink='#ff85c6',violet='#bf9dff',grey='#aaaab3';
  const fmt=(v,n=2)=>v.toFixed(n).replace('.',',').replace('-','−');
  const short=v=>String(v).replace('.',',').replace('-','−');
  const exp=n=>'10'+String(n).split('').map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'['0123456789-'.indexOf(c)]).join('');
  const lin=(a,b,N,fn)=>Array.from({length:N+1},(_,i)=>{let x=a+(b-a)*i/N;return [x,fn(x)]});
  function graph(id,domain,range,xt,yt,xname,yformat=short){
    const cv=$(id),ctx=cv.getContext('2d'),w=cv.clientWidth,h=cv.clientHeight;
    const scale=window.devicePixelRatio||1;
    cv.width=Math.round(w*scale);cv.height=Math.round(h*scale);
    ctx.setTransform(scale,0,0,scale,0,0);
    ctx.font='12px Menlo, monospace';ctx.lineJoin='round';
    const l=50,r=w-(xname.length>1?56:30),t=13,b=h-32;
    const X=x=>l+(r-l)*(x-domain[0])/(domain[1]-domain[0]);
    const Y=y=>b-(b-t)*(y-range[0])/(range[1]-range[0]);
    function draw(points,color,width=1,dash=[]){
      ctx.beginPath();ctx.strokeStyle=color;ctx.lineWidth=width;ctx.setLineDash(dash);
      for(const [x,y] of points)ctx.lineTo(x,y);
      ctx.stroke();ctx.setLineDash([]);
    }
    function line(pts,color,width=2,dash=[]){
      ctx.save();ctx.beginPath();ctx.rect(l-1,t-1,r-l+2,b-t+2);ctx.clip();
      draw(pts.map(([x,y])=>[X(x),Y(y)]),color,width,dash);ctx.restore();
    }
    function dot(x,y,color){
      ctx.fillStyle=color;ctx.beginPath();ctx.arc(X(x),Y(y),3.6,0,2*Math.PI);ctx.fill();
    }
    function label(x,y,s,align='center',color=grey){
      ctx.fillStyle=color;ctx.textAlign=align;ctx.fillText(s,x,y);
    }
    for(const y of yt){
      draw([[l,Y(y)],[r,Y(y)]],y===0?'#54545e':'#2c2c32');
      label(l-8,Y(y)+4,yformat(y),'right');
    }
    for(const x of xt){
      draw([[X(x),t],[X(x),b]],'#202026');label(X(x),h-9,short(x));
    }
    label(w-1,h-9,xname,'right');
    return {line,dot,label,X,Y,t,b,small:w<460};
  }
  function scatter(){
    const model=chosen('source'),focus=chosen('plot')==='focus';
    const stats=data.scatter.find(r=>r.model===model&&r.N===1600&&r.h===.05);
    const path=data['scatter-paths'].filter(r=>r.model===model);
    const inward=model==='directed';
    const narrow=$('tailplot').clientWidth<430;
    if(!focus){
      const ymin=inward?-26:-16;
      const g=graph('tailplot',[400,2100],[ymin,ymin+3],
        narrow?[400,1200,2000]:[400,800,1200,1600,2000],[0,1,2,3].map(j=>ymin+j),'v',exp);
      const pts=path.filter(p=>p.v>=400&&p.v<=2100);
      g.line(pts.map(p=>[p.v,Math.log10(Math.abs(p.outer))]),mint,2.6);
      g.line(pts.map(p=>[p.v,Math.log10(Math.abs(stats.outer2000)*(2000/p.v)**3)]),violet,1.5,[4,5]);
      for(const p of pts.filter(p=>p.v%400===0))g.dot(p.v,Math.log10(Math.abs(p.outer)),mint);
      put('waveTitle','Внешний горизонт, |rφ|');
      put('waveKey','Пунктир ∝ v⁻³');
      put('fitName','Показатель спада амплитуды');
      put('fit',`p ≈ ${fmt(stats.p_late,3)}`);
      put('waveNote',`При аппроксимации |rφ| ∝ v⁻ᵖ показатель меняется с ${fmt(stats.p_early,3)} на участке 800–1200 до ${fmt(stats.p_late,3)} на участке 1600–2100. Это оценка на конечном интервале времени v.`);
    }else{
      const ticks=inward?[-40,-30,-20,-10,0,10,20,30]:[-20,-10,0,10,20,30,40,50];
      const g=graph('tailplot',[100,2000],[ticks[0],ticks.at(-1)],
        narrow?[200,1000,1800]:[200,600,1000,1400,1800],ticks,'v',exp);
      const pts=path.filter(p=>p.v>=100&&p.v<=2000);
      const curve=pts.map(p=>[p.v,Math.log10(p.excess)]);
      const i=pts.findIndex(p=>p.excess>=1);
      g.line(curve.slice(0,i+1),mint,2.5);g.line(curve.slice(i),grey,1.7,[4,4]);
      g.line([[stats.v_focus,ticks[0]],[stats.v_focus,ticks.at(-1)]],pink,1,[3,4]);
      g.dot(stats.v_focus,0,pink);
      put('waveTitle','Изменение фокусировки Z − 1');put('waveKey','Один луч');
      put('fitName','Удвоение величины Z');
      put('fit',`v ≈ ${fmt(stats.v_focus,1)}`);
      put('waveNote','Z измеряет скорость уменьшения преобразованного радиуса вдоль луча. Розовая точка отмечает удвоение начального значения. Пунктир показывает дальнейшее решение уравнения на этом луче. Порог не определяет момент потери бита.');
    }
    put('sourceNote',inward?'Для направленной записи взята разность полей на поверхности с учётом самогравитации и без неё. На фиксированном фоне до захвата внешней волны от этой записи нет.':'Передатчик на сжимающейся поверхности испускает такой же импульс наружу. Это отдельный вариант начальных данных.');
    $('tailplot').setAttribute('aria-label',$('waveNote').textContent+' '+$('fit').textContent);
  }
  function pressure(){
    const s=Number(chosen('law'));
    const row=data.pressure.find(r=>r.s===s);
    const g=graph('metricplot',[1,2.6],[-.4,1],[1,1.4,1.8,2.2,2.6],[-.4,-.2,0,.2,.4,.6,.8,1],'y');
    g.line(lin(1,2.6,400,r=>studyModel.metric(r,s)),violet,2.6);
    put('degree',s+1);
    if(row.inner){
      for(const root of [row.inner,row.outer]){
        g.line([[root,-.4],[root,0]],mint,1,[3,4]);g.dot(root,0,mint);
      }
      put('roots',fmt(row.inner,4)+' · '+fmt(row.outer,4));
      put('metricNote',`Отмечены два корня до начала облучения. При заданном потоке с ΔM = 10⁻⁴ модель вещества достигает границы Γ = 0 при v ≈ ${fmt(row.exit_v,3)}.`);
    }else{
      put('roots','Корней нет');
      put('metricNote','Минимум f положителен. При этой массе внутренний горизонт отсутствует и механизм перехода через него неприменим.');
    }
    $('metricplot').setAttribute('aria-label',$('metricNote').textContent);
  }
  function noise(){
    const row=data.detector[Number($('case').value)],mode=chosen('clockMode'),square=mode==='square';
    const [mu,tv,p]=studyModel.reading(row,mode);
    const g=graph('noiseplot',square?[0,2.5]:[-2.5,2.5],[0,1],
        square?[0,.5,1,1.5,2]:[-2,-1,0,1,2],[0,.25,.5,.75,1],square?'|Z|':'Z');
    const gauss=(x,m)=>studyModel.normal(x,m,row.sigma);
    for(const sign of [-1,1]){
      const pts=lin(square?0:-2.5,2.5,350,x=>gauss(x,sign*mu)+(square?gauss(-x,sign*mu):0));
      g.line(pts,sign<0?violet:mint,sign<0?3:2.3,sign>0&&tv<.01?[6,5]:[]);
    }
    put('risk',fmt(p*100,3)+' %');
    put('noiseNote',`TV = ${fmt(tv,5)}. ${square?'На оси показан корень из квадрата показания. При потере знака распределения совпадают.':`Время пика T = ${fmt(row.arrival,5)}. Смещение относительно случая без потока составляет ${fmt(row.delay,5)}.`}`);
    $('noiseplot').setAttribute('aria-label',$('noiseNote').textContent+' Ошибка '+$('risk').textContent);
  }
  function thermal(){
    const rows=data.thermal,inj=data['thermal-injections'][1+Number($('light').value)];
    const L=inj.injected_Lsun;
    const g=graph('fluxplot',[12,26],[-1.2,1.55],[13,16,19,22,25],[-1,0,1],'мкм',v=>short(10**v));
    for(const source of [false,true]){
      const color=source?pink:mint;
      const pairs=rows.map(r=>[r.pivot_um,Math.log10(source?studyModel.light(r,L):r.dered_mJy)]);
      g.line(pairs,color,1.4,source?[6,4]:[]);
      for(const p of pairs)g.dot(...p,color);
    }
    const limit=Math.min(...rows.map(r=>r.limit_Lsun));
    put('limit',fmt(limit,5)+' L☉');put('lightRead',short(L)+' L☉');
    $('light').setAttribute('aria-valuetext',$('lightRead').textContent);
    put('fluxNote',`На длине волны 20,795 мкм измерено 0,377 ± 0,010 мЯн. Дополнительный источник дал бы ${fmt(studyModel.light(rows[3],L),3)} мЯн. ${L>limit?'Выбранная светимость превышает верхнюю границу.':'Выбранная светимость не исключена этой проверкой.'}`);
    put('injected',`В синтетическом тесте с добавкой ${short(L)} L☉ обнаружено ${fmt(inj.flag_rate*100,2)} % из 10 000 сигналов. Без добавки доля ложных срабатываний составила 0,93 %.`);
    $('fluxplot').setAttribute('aria-label',$('fluxNote').textContent);
  }
  data.detector.forEach((row,i)=>{
    const label=row.family==='tail'?`Хвост · k = ${row.k} · ΔM = ${short(row.energy)}`:
        row.dose?`Импульс · ΔV = ${short(row.duration)} · Λ = ${short(row.dose)}`:'Без облучения';
    $('case').add(new Option(label,String(i)));
    if(row.k===4&&row.energy===.001)$('case').value=String(i);
  });
  const draw=()=>{scatter();pressure();noise();thermal()};
  for(const el of document.querySelectorAll('input,select'))el.oninput=draw;
  draw();
  new ResizeObserver(draw).observe($('tailplot'));
})();
