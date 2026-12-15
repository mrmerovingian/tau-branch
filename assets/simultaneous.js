(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'67');
  const val = k => Number(get(k).value);
  const put = (k,text) => {get(k).textContent=text;};
  const shown = num => String(num).replace('.',t(',','.')).replace('-','−');
  const fmt = (num,d) => shown(num.toFixed(d));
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



  let level=2;

  function windowPlot(){
    const step=val('offset'), k=10**(-level);
    const row=window.simultaneousData[(level-2)*501+step+100];
    const {beta:b,open,left,right,center,cap,width,included}=row;
    pressed('level',level);
    pressed('offset',step);
    put('offsetOut',fmt(step/100,2));
    // Evaluate the numerator after cancellation, including at small k.
    const y=x=>(b+(6+3*b*k)*x+(-3+9*k+3*b*k*k)*x*x+
            (-k+3*k*k+b*k**3)*x**3)/(3*(1+k*x));
    const X=x=>39+500*(x+.5)/2.25, Y=z=>17+220*(1.6-z)/4.6;
    let g=start;
    for(const v of [-.5,0,.5,1,1.5])g+=line(X(v),17,X(v),237)+label(X(v),258,shown(v));
    for(const v of [-3,-2,-1,0,1]){
      g+=line(39,Y(v),539,Y(v),v?grey:'#a0a1aa')+label(27,Y(v)+4,shown(v),'end');
    }
    if(open)g+='<rect x="'+X(left)+'" y="17" width="'+(X(right)-X(left))+
      '" height="220" fill="'+green+'" opacity=".12"/>';
    const points=(l,r)=>Array.from({length:181},(_,i)=>{
      const x=l+(r-l)*i/180;
      return X(x)+','+Y(y(x));
    });
    g+=line(X(cap),17,X(cap),237,purple,2)+trace(points(-.5,1.75),'#dadce5');
    if(open){
      const edge=(x,closed)=>'<circle cx="'+X(x)+'" cy="'+Y(0)+'" r="4" fill="'+
        (closed?green:'#080809')+'" stroke="'+green+'" stroke-width="1.8"/>';
      g+=trace(points(left,right),green,2.6)+line(X(left),Y(0),X(right),Y(0),green,2)+
        edge(left,false)+edge(right,included);
    }
    g+=dot(X(center),Y(y(center)),open?green:pink)+label(539,258,'x','end');
    get('windowPlot').innerHTML=g+'</g>';
    const display=open?'('+fmt(left,4)+t(' ; ',', ')+fmt(right,4)+(included?']':')'):'∅';
    put('interval',display);
    put('width',fmt(width,6));
    put('why',step<0?t('Максимум кривой ниже нуля. Нужного зазора нет ни на одном радиусе.','The maximum lies below zero. No radius meets the gap requirement.'):
      step===0?t('Кривая касается нуля. Сразу внутри шара зазор меньше κ, поэтому гладкая сшивка невозможна.','The curve touches zero. Just inside the ball the gap falls below κ, which rules out smooth matching.'):
      included?t('Левый конец исключён. Правый конец допустим, поскольку сразу внутри шара зазор больше κ.','The left endpoint is excluded. The right endpoint is allowed because the gap just inside the ball exceeds κ.'):
      t('Справа интервал обрывается при r = 1/√Λ. Оба конца исключены.','The interval stops at r = 1/√Λ. Both endpoints are excluded.'));
  }

  function ratePlot(){
    const a=val('power')/1000;
    const plateau=get('revision')?1:.25;
    put('powerOut',fmt(a,3));
    pressed('power',val('power'));
    const X=x=>29+502*x/1.1;
    let g=start;
    for(const x of [0,.125,.25,.5,.75,1,1.1]){
      const lbl=x===.125?'⅛':x===.25?'¼':x===.5?'½':x===.75?'¾':shown(x);
      g+=line(X(x),41,X(x),222)+label(X(x),245,lbl);
    }
    g+=label(550,220,'a','end');
    for(const [lo,y,name] of [[.125,92,t('Общая оценка','General estimate')],[plateau,181,t('Плато','Plateau')]]){
      g+=label(31,y-24,name,'start')+label(530,y-24,'a &lt; '+(lo===.125?'⅛':lo===1?'1':'¼'),'end');
      g+=line(X(0),y,X(lo),y,green,22)+line(X(lo),y,X(1),y,purple,22)+line(X(1),y,X(1.1),y,pink,22);
    }
    g+=line(X(a),76,X(a),109,'white',1.5)+line(X(a),165,X(a),198,'white',1.5)+dot(X(a),92,'white',5)+dot(X(a),181,'white',5);
    g+=label(Math.min(515,Math.max(X(a),44)),23,'a = '+fmt(a,3));
    get('ratePlot').innerHTML=g+'</g>';
    put('verdict',a<.125?t('В обоих режимах ошибка убывает быстрее поправки. Её коэффициент равен 2N/√3.','In both regimes the error decays faster than the correction. Its coefficient is 2N/√3.'):
      a<plateau?t('Коэффициент 2N/√3 установлен на плато. В общем случае пока получен только предел.','The coefficient 2N/√3 is established on the plateau. The general estimate gives only the limit here.'):
      a<1?t('В обоих режимах получен предел. Оценки пока не позволяют выделить коэффициент поправки.','Both estimates give the limit. The bounds do not yet resolve the correction coefficient.'):
      t('При ε = κᵃ и a ≥ 1 условие допустимости нарушено для всех достаточно малых κ.','For ε = κᵃ and a ≥ 1 the admissibility condition fails for all sufficiently small κ.'));
  }

  for(const group of ['level','offset','power']){
    document.querySelectorAll('[data-'+group+']').forEach(btn=>btn.addEventListener('click',()=>{
      if(group==='level')level=Number(btn.dataset.level);
      else get(group).value=btn.dataset[group];
      if(group==='power')ratePlot();else windowPlot();
    }));
  }
  get('offset').addEventListener('input',windowPlot);
  get('power').addEventListener('input',ratePlot);
  windowPlot();
  ratePlot();
})();
