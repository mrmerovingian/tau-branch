(() => {
  'use strict';
  const {opt,flow} = window.interior56;
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'56');
  const val = k => Number(get(k).value);
  const put = (k,text) => {get(k).textContent=text;};
  const shown = num => String(num).replace('.',t(',','.')).replace('-','−');
  const fmt = (num,d) => shown(num.toFixed(d));
  const power = num => String(num).split('').map(c=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]).join('');
  const scientific = num => {
    const [m,e]=num.toExponential(3).split('e');
    return shown(m)+' × 10'+power(Number(e));
  };
  const pressed=(group,v)=>document.querySelectorAll('[data-'+group+']').forEach(b=>{
    b.setAttribute('aria-pressed',b.dataset[group]===String(v));
  });
  const colours = ['#8ce5bd','#ff8cbb','#bd9aff'];
  const [green,pink,purple]=colours, grey='#38383e';
  const start='<g font-family="monospace" font-size="13" fill="#cccdd5">';
  const label=(x,y,s,a='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+a+'">'+s+'</text>';
  const line=(x,y,r,v,c=grey,w=1)=>'<path d="M'+x+' '+y+' L'+r+' '+v+'" stroke="'+c+'" stroke-width="'+w+'"/>';
  const dot=(x,y,c,r=4.3)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="#050506" stroke-width="1.4"/>';
  const trace=(pts,c,w=2)=>'<polyline fill="none" stroke="'+c+'" stroke-width="'+w+'" points="'+pts.join(' ')+'"/>';



  const state={lambda:0,mass:0,cap:1,display:0};
  const x=i=>65+i*58;
  const points=(a,X,Y)=>a.map((v,i)=>X(i)+','+Y(v));
  const position=(k,html)=>{get(k+'Plot').innerHTML=html+'</g>';};
  function peak(){
    const run=opt[state.lambda*6+val('level')], i=val('speed');
    const y=v=>222-v*183/run.L;
    let s=start;
    for(let j=0;j<=4;j++) {
      const v=run.L*j/4;
      s+=line(65,y(v),529,y(v))+label(56,y(v)+4,fmt(v,2),'end');
    }
    for(let j=0;j<=8;j+=2)s+=line(x(j),26,x(j),222)+label(x(j),248,j);
    const a=points(run.lengths,j=>x(j/10),y);
    s+='<polygon fill="'+green+'" opacity=".07" points="65,222 '+a.join(' ')+' 529,222"/>'+trace(a,green,2.5);
    const X=x(i/10),Y=y(run.lengths[i]);
    s+=line(x(run.b),39,x(run.b),222,green)+dot(x(run.b),39,green,5.5);
    s+=label(x(run.b),21,'b = '+fmt(run.b,3));
    s+=line(X,Y,X,222,purple,1.8)+dot(X,Y,purple,6)+label(551,248,'b');
    position('peak',s);
    put('levelOut','× '+(run.k>=1e6?'10'+power(Math.round(Math.log10(run.k))):run.k));
    put('speedOut',fmt(i/10,1));
    put('maxC',fmt(run.L,6));put('actualA',fmt(run.lengths[i],6));
    put('bestC',fmt(run.b,5));put('endA',fmt(Math.exp(-run.times[i]),5));
    const pc=fmt(100*run.lengths[i]/run.L,2);
    put('desc',t('Получено '+pc+' % максимума. ','This gives '+pc+'% of the maximum. ')+
      (Math.abs(i/10-run.b)<.051?t('Ближайшая точка сетки к вершине.','Nearest grid point to the peak.'):
       i/10>run.b?t('Кривизна достигает предела раньше.','Curvature reaches the cap earlier.'):
       t('Увеличение начальной скорости усилит сигнал до вершины.','Increasing the initial rate improves the signal up to the peak.')));
  }
  function cap(){
    const m=[3/16,1/3][state.mass],k=[4/9,1/2,2][state.cap],end=1/Math.sqrt(k);
    const f=r=>2*m-r+r*r*r/3;
    const v=f(Math.max(1,end)),finite=v>=-1e-12;
    const X=r=>x(8*(2-r)/1.3),Y=v=>171-109*v;
    let s=start;
    for(const a of [-.3,0,.6,1.2])s+=line(65,Y(a),529,Y(a),a?grey:'#9696a0')+label(53,Y(a)+4,shown(a),'end');
    for(const a of [2,1.5,1,.7])s+=label(X(a),230,shown(a));
    const rr=Array.from({length:201},(_,i)=>2-1.3*i/200);
    rr.push(end,1,1.5);rr.sort((a,b)=>b-a);
    for(let i=0;i<rr.length-1;i++) {
      const r=rr[i],b=rr[i+1],c=r<=end?'#55555e':f((r+b)/2)<0?pink:green;
      s+=line(X(r),Y(f(r)),X(b),Y(f(b)),c,2.6);
    }
    s+=line(X(end),13,X(end),205,'#bdbdc8')+dot(X(end),Y(f(end)),finite?green:pink,5);
    s+=dot(X(Math.max(1,end)),Y(v),finite?green:pink,5)+label(552,230,'r');
    position('cap',s);
    put('min',Math.abs(v)<1e-12?'0':fmt(v,5));
    put('verdict',finite?t('Ограничено','Bounded'):t('Без границы','Unbounded'));
    get('verdict').style.color=finite?green:pink;
    put('meaning',finite?t('Даже касание нуля допускает конечную оценку. Сравнение ведётся по всем решениям с заданными начальными параметрами.','Even a zero at the minimum permits a finite bound across solutions with these initial parameters.'):
      t('В разных решениях поле может измениться сколь угодно сильно до достижения предела K. В каждом отдельном опыте изменение конечно.','The field change can be arbitrarily large across solutions below the same cap. Each individual run is finite.'));
  }
  function records(){
    const j=val('time'),mode=state.display,arr=flow[j][mode],sign=mode===2?1:-1;
    const f=arr[64],scale=Math.max(.1,...arr.map(Math.abs))*1.12;
    const y=a=>114-95*a/scale;
    let s=start;
    for(let a=-2;a<=2;a++){
      const v=scale*a/2;
      s+=line(65,y(v),529,y(v),a?grey:'#8c8c94')+label(54,y(v)+4,fmt(v,2),'end');
      s+=line(x(4+2*a),19,x(4+2*a),209)+label(x(4+2*a),235,shown(2*a));
    }
    const pts=a=>points([...arr,arr[0]],i=>x(i/16),v=>y(a*v));
    s+=trace(pts(1),green,sign===1?5:2.6)+trace(pts(sign),purple,sign===1?1.8:2.6);
    s+=dot(x(4),y(f),green,5)+dot(x(4),y(sign*f),purple,sign===1?3:5);
    position('field',s+label(552,235,'x'));
    put('mode',['χ(x)','∂χ / ∂t','ln A(x)'][mode]);
    put('plusC',fmt(f,5));put('minusA',fmt(sign*f,5));put('timeOut',fmt(j/4,2));
    put('rad',j>24?scientific(Math.exp(-j/4)):fmt(Math.exp(-j/4),5));put('change','0');
  }
  for(const [k,render] of Object.entries({lambda:peak,mass:cap,cap,display:records})){
    pressed(k,state[k]);
    document.querySelectorAll('[data-'+k+']').forEach(button=>button.addEventListener('click',()=>{
      state[k]=Number(button.dataset[k]);pressed(k,state[k]);render();
    }));
  }
  for(const k of ['level','speed'])get(k).addEventListener('input',peak);
  get('time').addEventListener('input',records);
  get('peakPlot').addEventListener('click',e=>{
    const box=get('peakPlot').getBoundingClientRect();
    get('speed').value=Math.round(((e.clientX-box.left)*560/box.width-65)*10/58);peak();
  });
  peak();cap();records();
})();
