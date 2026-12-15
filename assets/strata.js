(() => {
  'use strict';
  const t=(r,e)=>document.documentElement.lang==='ru'?r:e;
  const el=id=>document.getElementById(id+'51');
  const val=id=>Number(el(id).value);
  const put=(id,s)=>{el(id).textContent=s;};
  const set=(id,s)=>{put(id+'Out',s);el(id).setAttribute('aria-valuetext',s);};
  const fmt=(n,k=2)=>n.toFixed(k).replace('.',t(',','.')).replace('-','−');
  function number(n){
    if(n===0 || n===1)return String(n);
    if(n>=.001 && n<1000)return fmt(n,n<.01?5:n<1?4:n<10?2:1);
    const [v,p]=n.toExponential(2).split('e');
    return fmt(Number(v))+'·10'+[...String(Number(p))].map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'['0123456789-'.indexOf(c)]).join('');
  }
  const data=window.phaseStrata;
  const geometry=()=>data[document.querySelector('[name="shape51"]:checked').value];
  const mint='#8ce5bd',purple='#c3a2ff';
  const label=(x,y,s,a='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+a+'" font-size="17" fill="#c2c2cd">'+s+'</text>';
  const stroke=(a,b,c='#52525c',size=1)=>'<line x1="'+a[0]+'" y1="'+a[1]+'" x2="'+b[0]+'" y2="'+b[1]+'" stroke="'+c+'" stroke-width="'+size+'"/>';
  const dot=(x,y,c=purple)=>'<circle cx="'+x+'" cy="'+y+'" r="5.5" fill="'+c+'" stroke="#111116" stroke-width="1.5"/>';
  const curve=(pairs,c=mint)=>'<polyline fill="none" stroke="'+c+'" stroke-linejoin="round" stroke-width="3" points="'+pairs.join(' ')+'"/>';
  function cube(d){
    const point=([x,y,z])=>[105+49*x-38*y,101+22*x+29*y-46*z];
    let lines='';
    for(let i=0;i<3;i++){
      for(const a of [-1,1])for(const b of [-1,1]){
        const p=[a,b],q=[a,b];
        p.splice(i,0,-1);q.splice(i,0,1);
        lines+=stroke(point(p),point(q),'#696971',1.25);
      }
    }
    if(d===2){
      const polygon=[[-1,-1,0],[1,-1,0],[1,1,0],[-1,1,0]].map(point);
      lines+='<polygon points="'+polygon.join(' ')+'" fill="'+purple+'" fill-opacity=".35" stroke="'+purple+'" stroke-width="2"/>';
    }
    if(d===1)lines+=stroke(point([0,0,-1]),point([0,0,1]),purple,4);
    if(d===0)lines+=dot(...point([0,0,0]));
    return lines+label(105,222,'d = '+d);
  }
  function profile(){
    const row=geometry(), n=8*2**val('depth'), count=n/8;
    set('depth',count===1?'1':'1/'+count);
    let out=cube(row.d);
    for(const y of [0,.5,1]){
      const v=189-158*y;
      out+=stroke([254,v],[536,v])+label(244,v+5,fmt(y,y===.5?1:0),'end');
    }
    const points=[];
    for(let i=-n;i<=n;i++)points.push([395+141*i/n,189-158*row.profile[Math.abs(i)]]);
    out+=stroke([395,31],[395,189],purple)+curve(points)+dot(395,31);
    for(const x of [-1,0,1])out+=label(395+141*x,218,fmt(x,0));
    out+=label(461,218,'x');
    el('fieldPlot').innerHTML=out;
    put('limit',fmt(row.limit,5));put('mean',fmt(row.mean,5));put('away',fmt(row.profile[n],5));
    el('exact').hash='strata-'+(4+row.d);
    put('shapeNote',t('При x = 0 поле ψ = ','At x = 0 the field is ψ = ')+fmt(row.axis,5)+'. '+
      [t('Центральная траектория остаётся в этой точке.','The central trajectory stays at this point.'),
       t('Значение одинаково вдоль всей прямой.','The value is constant along the entire line.'),
       t('С обеих сторон плоскости предел один и тот же.','Both sides of the plane have the same limit.')][row.d]);
  }
  function axes(maxY){
    let out='';
    for(const f of [0,.5,1]){
      const y=180-158*f;
      const v=maxY*f;
      out+=stroke([97,y],[538,y])+label(84,y+6,Number.isInteger(v)&&v<1000?v:number(v),'end');
    }
    for(let j=0;j<=6;j++)out+=label(97+73.5*j,210,j);
    return out;
  }
  function power(){
    const d=geometry().d,k=4-d,p=val('exponent'),a=p-k;
    set('exponent',fmt(p,2));
    const integral=x=>a===0?x:Math.expm1(a*x)/a;
    const top=integral(6);
    el('powerPlot').innerHTML=axes(top)+curve(Array.from({length:241},(_,i)=>[97+i*441/240,180-158*integral(i/40)/top]),purple);
    put('dim',d);put('critical',k);put('atInf',a<0?number(-1/a):'∞');
    put('threshold',[
      t('При p ≥ 4 нет даже отдельных исключительных точек.','At p ≥ 4 even isolated exceptional points are ruled out.'),
      t('При p ≥ 3 исключения не могут заполнить отрезок положительной длины.','At p ≥ 3 exceptions cannot cover a segment of positive length.'),
      t('При p ≥ 2 исключения не могут заполнить участок плоскости положительной площади.','At p ≥ 2 exceptions cannot cover a patch of positive area.')
    ][d]);
    put('powerNote',a===0?t('На пороге Iₚ = t. Интеграл растёт логарифмически при ε → 0.','At the threshold Iₚ = t. The integral diverges logarithmically as ε → 0.'):
      a>0?t('Выше порога интеграл расходится как степень обратного радиуса.','Above the threshold the integral diverges as a power of the inverse radius.'):
      t('Ниже порога интеграл конечен. Выбранное точное решение сохраняет исключения.','Below the threshold the integral is finite. The selected exact solution retains its exceptional set.'));
  }
  function rigidity(){
    const a=val('holder'),b=val('growth'),m=Math.round((a-b)*100)/100;
    set('holder',fmt(a));set('growth',fmt(b));put('margin',fmt(m));
    put('product',m>0?'0':m<0?'∞':t('константа','constant'));
    put('sufficient',m>0?t('выполнен','met'):t('нет вывода','inconclusive'));
    put('rigidNote',m>0?t('Условие достаточно. Средние поля сходятся к одному значению во всех точках связной компоненты.','The condition suffices. Field averages approach a single value at every point of the connected component.'):
      t('Данная оценка не решает вопрос. Наличие исключений отсюда не следует.','This estimate is inconclusive. It does not imply that exceptions occur.'));
  }
  function clocks(){
    const rows=data.clocks.rows,j=val('start'),centre=j===rows.length;
    const [,time,fraction]=centre?[0,Infinity,0]:rows[j];
    const points=rows.map((row,i)=>[97+i*441/192,180-158*row[1]/15]);
    let out=axes(15)+curve(points);
    if(!centre)out+=stroke([points[j][0],180],points[j],purple)+dot(...points[j]);
    el('timePlot').innerHTML=out;
    set('start',centre?'0':number(10**(-j/32)));
    put('time',centre?'∞':fmt(time,5));put('remaining',number(fraction));
    put('final',centre?'0':fmt(data.point.limit,5));
    put('timeNote',centre?t('Центральная геодезическая никогда не пересекает горизонт. У точки нулевой объём.','The central geodesic never crosses the horizon. A point has zero volume.'):
      j===0?t('Прибор стартует на самом горизонте.','The detector starts on the horizon.'):
      t('При любом ненулевом старте внутри горизонта время выхода конечно. Ближе к центру оно растёт логарифмически.','Every nonzero launch radius inside the horizon gives a finite exit time. Near the centre it grows logarithmically.'));
  }
  // Simpson quadrature for the normal distribution on the displayed range.
  function normal(x){
    const n=128,h=x/n;
    let sum=1+Math.exp(-x*x/2);
    for(let i=1;i<n;i++)sum+=(i%2?4:2)*Math.exp(-.5*(i*h)**2);
    return .5+h*sum/(3*Math.sqrt(2*Math.PI));
  }
  const pct=p=>fmt(100*p,4)+'%';
  const harmonic=new Float64Array(101001);
  for(let j=1;j<harmonic.length;j++)harmonic[j]=harmonic[j-1]+1/j;
  function memory(){
    const square=document.querySelector('[name="sense51"]:checked').value==='square';
    const J=val('epoch'),N=val('samples');
    set('epoch',J);set('samples',N);
    const energy=n=>square?0:harmonic[J+n]-harmonic[J];
    const prob=n=>normal(Math.sqrt(energy(n)));
    let low=0,high=100000;
    const cutoff=1.6448536269514722**2;
    while(high>low+1){
      const mid=(high+low)>>1;
      if(energy(mid)<cutoff)low=mid;else high=mid;
    }
    put('need',square?'∞':high);put('single',pct(prob(1)));put('success',pct(prob(N)));
    let out='';
    const x=n=>65+91*Math.log10(n),y=p=>181-312*(p-.5);
    for(const level of [50,75,95,100]){
      const py=y(level/100);
      out+=stroke([65,py],[520,py],level===95?'#766290':'#484852')+
           label(52,py+(level===95?10:level===100?3:5),level,'end');
    }
    const pairs=[];
    for(let j=0;j<=5;j++)out+=label(x(10**j),214,['1','10','100','1 000','10 000','100 000'][j]);
    for(let j=0;j<=250;j++){
      const n=Math.round(10**(j/50));
      pairs.push([x(n),y(prob(n))]);
    }
    out+=curve(pairs)+stroke([x(N),181],[x(N),y(prob(N))],purple)+dot(x(N),y(prob(N)));
    el('memoryPlot').innerHTML=out;
    put('memoryNote',square?t('При возведении в квадрат знак теряется. Распределения совпадают при любой длине серии.','Squaring removes the sign. The distributions agree for any series length.'):
      t('Квадраты амплитуд образуют расходящийся гармонический ряд. С любого старта точность стремится к 100 % при N → ∞.','The squared amplitudes form a divergent harmonic series. For any fixed start the success probability tends to 100% as N → ∞.'));
  }
  // Eq. (17). Substitute r=2t² to resolve small radii in the distance law.
  function detectorNorm(L){
    if(!L)return 3/(4*Math.PI);
    const count=1024;
    let sum=0;
    for(let i=1;i<count;i++){
      const t=i/count,r=2*t*t,x=L/r;
      const measure=3*(1-.75*r+r**3/16)*4*t;
      sum+=(i%2?4:2)*measure*(2*Math.atan(x)/x-Math.log1p(x*x)/(x*x));
    }
    return Math.sqrt(sum/(3*count))/(2*Math.PI);
  }
  function detector(){
    const j=val('window'),L=j===0?0:10**((j-41)/20),R=val('contrast');
    set('window',number(L));set('contrast',fmt(R,1));
    const n=detectorNorm(L),p=normal(R*n);
    put('norm',fmt(n,8));put('ceiling',pct(p));put('error',pct(1-p));
  }
  for(const input of document.querySelectorAll('[name="sense51"]'))input.addEventListener('change',memory);
  for(const input of document.querySelectorAll('[name="shape51"]'))input.addEventListener('change',()=>{
    el('exponent').value=4-geometry().d;profile();power();
  });
  for(const [id,fn] of Object.entries({depth:profile,exponent:power,holder:rigidity,growth:rigidity,start:clocks,window:detector,contrast:detector,epoch:memory,samples:memory})){
    el(id).addEventListener('input',fn);
    for(const button of document.querySelectorAll('[data-'+id+']')){
      button.addEventListener('click',()=>{el(id).value=button.dataset[id];fn();});
    }
  }
  for(const button of document.querySelectorAll('[data-shift]')){
    button.addEventListener('click',()=>{el('exponent').value=4-geometry().d+Number(button.dataset.shift);power();});
  }
  profile();power();rigidity();clocks();memory();detector();
})();
