(() => {
  'use strict';
  const ru=document.documentElement.lang==='ru';
  const t=(r,e)=>ru?r:e;
  const el=id=>document.getElementById(id+'50');
  const put=(id,text)=>{ el(id).textContent=text; };
  const fmt=(x,n)=>x.toFixed(n).replace('.',t(',','.')).replace('-','−');
  const mint='#8ce5bd',violet='#bd9aff';
  function line(points,color){
    return '<polyline fill="none" stroke="'+color+'" stroke-width="3" stroke-linejoin="round" points="'+points.join(' ')+'"/>';
  }
  function tick(x,y,label,anchor='middle'){
    return '<text fill="#bebec9" font-size="16" text-anchor="'+anchor+'" x="'+x+'" y="'+y+'">'+label+'</text>';
  }
  function marks(y,label){
    return '<path d="M48 '+y+'H530" stroke="#474750"/>'+tick(37,y+5,label,'end');
  }
  function showBit(){
    const sign=Number(document.querySelector('input[name="bit50"]:checked').value);
    const plus=sign===1;
    const label=plus?'+':'−';
    let plot=marks(18,'+1')+marks(94,'0')+marks(170,'−1');
    plot+='<path d="M289 10V175" stroke="#73737d" stroke-dasharray="4 5"/>';
    for(const k of [-1,0,1]) plot+=tick(289+241*k,199,k===0?'0':fmt(k/10,1));
    for(const right of [false,true]){
      const points=[];
      for(let j=0;j<=128;j++){
        const z=j/64-1;
        const y=Math.abs(z)<1?Math.exp(-z*z/(1-z*z)):0;
        points.push((48+241*(Number(right)+j/128))+','+(94-76*y*(right?1:sign)));
      }
      const color=right?mint:violet;
      plot+='<polygon points="'+points.join(' ')+'" fill="'+color+'" opacity=".09"/>'+line(points,color);
    }
    el('splitPlot').innerHTML=plot;
    put('readIn',label);
    put('bitNote',t('Бит '+Number(plus)+'. Внутри знак '+label+'. При равных шансах сообщений внешний прибор может лишь угадать бит.','Bit '+Number(plus)+'. The interior sign is '+label+'. With equal prior probabilities the exterior observer can only guess the bit.'));
  }
  function showTracks(){
    const row=window.clockSamples[Number(el('amplitude').value)];
    const {a,first,delta}=row;
    let plot='';
    for(const y of [0,.5,1,1.5])plot+=marks(180-y*108,fmt(y,Number(y%1!==0)));
    for(const x of [0,.25,.5,.75,1])plot+=tick(48+x*482,211,(x*100)+'%');
    for(const d of ['in','out']){
      const points=row[d].map((y,j)=>(48+482*j/256)+','+(180-108*y));
      plot+=line(points,d==='in'?violet:mint);
    }
    el('tracks').innerHTML=plot;
    put('a',fmt(a,3));
    el('amplitude').setAttribute('aria-valuetext',fmt(a,3));
    put('peakIn',fmt(Math.max(...row.in.map(Math.abs)),5));
    put('peakOut',fmt(Math.max(...row.out.map(Math.abs)),5));
    put('arrival',first===null?t('никогда','never'):fmt(first,5));
    const status=first===null?
      t('Фронт не достигает этой внешней траектории. Поле на ней равно нулю за всё собственное время.','The front never reaches this exterior trajectory. The field stays exactly zero for its entire lifetime.'):
      first>5.00495553?
      t('Прибор выключился до прихода. Сигнал придёт позже, за пределами показанного окна.','The detector stopped recording before arrival. The signal reaches it after this time window.'):
      t('Фронт проходит во время измерения. Оба прибора регистрируют ненулевое поле.','The wavefront arrives during the window. Both receivers measure a nonzero field.');
    put('verdict','Δ = '+fmt(delta,5)+'. '+status);
  }
  function showRisk(){
    const n=Number(el('bins').value);
    const x=(Number(el('noise').value)/100)**3;
    const sampling=1/((n+1)**2), noise=x**(2/3);
    const pct=y=>fmt(y*100,2)+'%';
    put('n',String(n)); put('x',fmt(x,6));
    el('noise').setAttribute('aria-valuetext',fmt(x,6));
    put('floorN',pct(sampling)); put('floorX',pct(noise)); put('risk',pct(Math.max(sampling,noise)));
  }
  document.querySelectorAll('input[name="bit50"]').forEach(x=>x.addEventListener('change',showBit));
  document.querySelectorAll('[data-a50]').forEach(b=>b.addEventListener('click',()=>{
    el('amplitude').value=b.dataset.a50; showTracks();
  }));
  el('amplitude').addEventListener('input',showTracks);
  for(const id of ['bins','noise'])el(id).addEventListener('input',showRisk);
  showBit(); showTracks(); showRisk();
})();
