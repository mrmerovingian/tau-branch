(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'63');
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


  // Integrate in the angle of z = start + length * sin²(angle).
  // This keeps narrow endpoint regions resolved at small rho.
  const nodes=[];
  for(let i=0;i<=320;i++){
    const angle=i*Math.PI/640;
    nodes.push([Math.sin(angle)**2,Math.sin(2*angle)*Math.PI/1920*(i===0||i===320?1:i%2?4:2)]);
  }
  function kernel(x){
    let a=1,b=Math.sqrt(1+x);
    for(let i=0;i<10&&Math.abs(b-a)>1e-15;i++) [a,b]=[(a+b)/2,Math.sqrt(a*b)];
    return 1/a**4;
  }
  // Interior maximizer in example 2 from notes/coefficient.md, section 13.
  const cases=[[1,.5],[.51,.5],[1,.01]];
  const pct=f=>fmt(f*100,2)+' %';
  let model;
  function select(i){
    pressed('study',i);
    const [M,rho]=cases[i],t0=rho*rho,D=1-t0,H=4*M*M-1,beta=2*(1-rho)**4-1;
    const a=i===1 ? .56033610717221156 : D,C=D-a;
    const I=beta>0?Math.max(0,H-D/beta**2):0;
    const integrate=(len,f)=>len*nodes.reduce((sum,[z,w])=>sum+w*f(z*len),0);
    const left=len=>C===0?len:integrate(len,x=>kernel(x*C/(t0*(1-a+x))));
    const L=left(a),J=I*(1-rho)**4;
    const shell=integrate(C,x=>kernel((a+x)*(C-x)/t0));
    const R=H-I+shell,A=Math.sqrt(L)+Math.sqrt(R),B=A*A+2*J;
    const l=A*Math.sqrt(L)/B,c=2*J/B,r=A*Math.sqrt(R)/B;
    const atom=r*shell/R,eta=-J/B;
    const cumulative=s=>{
      if(s<1)return l*left(Math.max(0,s-1+a))/L;
      if(s<1+I)return l+c*(s-1)/I;
      return l+c+r*(shell+Math.min(s-1-I,H-I))/R;
    };
    put('parameters','M = '+shown(M)+'   ·   ρ = '+shown(rho));
    put('coefficientC',fmt(B**.25/rho,6));put('eta',fmt(eta,6));
    put('shell',pct(atom));
    put('reading',[
      t('В этом режиме треть энергии приходится на радиусы от ½ до 1, ещё две трети — от 1 до 2.','One third of the energy lies between radii ½ and 1, the other two thirds between 1 and 2.'),
      t('В пределе на радиусе 1 возникает скачок. Число в правой колонке даёт его величину.','A jump develops at radius 1 in the limit. The energy on that sphere gives the size of the jump.'),
      t('Между квадратами радиусов 1 и ','Between squared radii 1 and ')+fmt(1+I,4)+t(' заключено ',' the fraction of energy is ')+pct(c)+'.'
    ][i]);
    put('duration',I>0?t('Здесь собственное время сокращается как b в указанной отрицательной степени с поправкой к показателю, стремящейся к нулю.','Proper time decreases as b raised to the negative exponent shown, up to a correction to that exponent that tends to zero.'):t('Нулевой показатель допускает медленное сокращение собственного времени. Он не гарантирует прибору фиксированного времени на чтение.','A zero exponent allows a slow decrease in proper time. It gives no guaranteed duration for a detector reading.'));
    const min=t0,max=4*M*M;
    const x=v=>75+430*(v-min)/(max-min), y=v=>195-176*v;
    let svg=start;
    for(const v of [0,.25,.5,.75,1])svg+=line(75,y(v),505,y(v))+label(65,y(v)+4,100*v+'%','end');
    const ticks=i===1?[min,.5,.75,1]:[min,1,2,3,4];
    for(const v of ticks)svg+=label(x(v),218,shown(v));
    svg+=label(505,241,'r²','end');
    const path=[[x(min),y(0)]];
    for(let j=0;j<=120;j++){
      const s=1-a+j*a/120;
      path.push([x(s),y(j===120?l:cumulative(s))]);
    }
    path.push([x(1),y(l+atom)],[x(1+I),y(l+c+atom)],[x(max),y(1)]);
    svg+=trace(path,green,2.8);
    if(atom>0)svg+=line(x(1),y(l),x(1),y(l+atom),pink,3.8);
    model={x,y,cumulative,svg};
    const box=get('position');
    box.min=min;box.max=max;box.step=.0001;
    unit();
  }
  function display(){
    const s=val('position'),{x,y,cumulative,svg}=model;
    const v=cumulative(s);
    put('positionOut',fmt(s,4));put('enclosedC',pct(v));
    get('series').innerHTML=svg+line(x(s),13,x(s),199,'#92929a')+dot(x(s),y(v),'white',5)+'</g>';
  }
  function unit(){get('position').value=1;display();}
  get('unit').addEventListener('click',unit);
  get('position').addEventListener('input',display);
  document.querySelectorAll('[data-study]').forEach(el=>el.addEventListener('click',()=>select(+el.dataset.study)));
  select(0);
})();
