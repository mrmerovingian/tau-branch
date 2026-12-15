(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'62');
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
  const cases=[[1,.5],[.51,.5],[1,.01]];
  let graph;
  function profile(){
    const rho=val('rho'),M=val('mass'),H=4*M*M-1,t0=rho*rho,D=1-t0;
    put('massOut',fmt(M,3));put('rhoOut',fmt(rho,2));
    pressed('case',cases.findIndex(([m,r])=>m===M&&r===rho));
    const beta=2*(1-rho)**4-1,h0=D/(1/t0+Math.log(t0))**2;
    const deep=beta>0&&H>D/beta**2;
    const inner=H<h0;
    const old=2**1.25*Math.log(1/rho)/D**.75;
    const at=u=>{
      if(deep){
        const I=H*u;
        return ((Math.sqrt(D)+Math.sqrt(H-I))**2+2*(1-rho)**4*I)**.25/rho;
      }
      const a=u*D,C=D-a;
      let l=0,r=0;
      for(const [z,w] of nodes){
        const x=a*z,y=C*z;
        l+=w*kernel(x*C/(t0*(1-a+x)));
        r+=w*kernel(y*(D-y)/t0);
      }
      return Math.sqrt(Math.sqrt(a*l)+Math.sqrt(H+C*r))/rho;
    };
    let optimum=deep?1-D/(H*beta**2):1;
    if(inner){
      let lo=0,hi=1;
      for(let j=0;j<50;j++){
        const a=(2*lo+hi)/3,b=(lo+2*hi)/3;
        if(at(a)<at(b)) lo=a;else hi=b;
      }
      optimum=(lo+hi)/2;
    }
    const apex=at(optimum);
    const points=Array.from({length:121},(_,i)=>i/120);
    for(let i=1;i<24;i++)points.push(1-2**(-i),2**(-i));
    points.push(optimum);
    points.sort((a,b)=>a-b);
    const values=points.map(at);
    const min=Math.min(...values,old),max=Math.max(apex,old),span=max-min;
    const high=max+.07*span,low=Math.max(0,min-.07*span);
    const x=u=>76+433*u,y=v=>196-(v-low)*174/(high-low);
    let svg=start;
    for(let j=0;j<=4;j++){
      const v=low+(high-low)*j/4;
      svg+=line(76,y(v),509,y(v))+label(67,y(v)+4,fmt(v,high>100?1:2),'end')+label(x(j/4),221,shown(j/4));
    }
    svg+=label(509,247,deep?'I / H':'a / D','end')+line(x(0),y(old),x(1),y(old),purple,2.4);
    svg+=trace(values.map((v,i)=>[x(points[i]),y(v)]),green,2.6)+dot(x(optimum),y(apex),green,6.5);
    graph={x,y,at,optimum,svg,deep,H,D};
    put('oldA',fmt(old,6));put('optC',fmt(apex,6));
    put('mark',deep?'I = '+fmt(H*optimum,6):'a = '+fmt(D*optimum,6));
    put('axis',t('Коэффициент роста','Growth coefficient'));
    put('caption',deep?t('По горизонтали ширина центрального участка I в долях H = 4M² − 1. Параметр a = 1 − ρ².','The horizontal axis shows the central width I as a fraction of H = 4M² − 1. Here a = 1 − ρ².'):t('По горизонтали длина левого участка профиля a в долях D = 1 − ρ². Ширина центрального участка I равна нулю.','The horizontal axis shows the left profile length a as a fraction of D = 1 − ρ². The central width I is zero.'));

    put('regime',deep?t('Оптимальная ширина I положительна. В начале измерения наблюдатель уже видит часть поля. Она вычитается из конечного значения.','The optimal width I is positive. The observer already sees part of the field at the start of the measurement. This contribution is subtracted from the final value.'):inner?t('Максимум лежит внутри интервала. Он единственен и вычисляется численно.','The unique maximum lies inside the interval. Its position is computed numerically.'):t('Максимум на правом конце. Его точное значение равно √(√D + √H) / ρ, где H = 4M² − 1.','The maximum is at the right endpoint. Its exact value is √(√D + √H) / ρ, where H = 4M² − 1.'));
    selectBest();
  }
  function selectBest(){
    get('pick').value=Math.round(1000*graph.optimum);
    pick(graph.optimum);
  }
  function pick(u){
    const {x,y,at,svg,deep,D,H}=graph;
    const chosen=at(u);
    put('pickOut',(deep?'I = ':'a = ')+fmt((deep?H:D)*u,6));
    put('actual',fmt(chosen,6));
    get('series').innerHTML=svg+line(x(u),16,x(u),201,'#92929a')+dot(x(u),y(chosen),'#fff',4.5)+'</g>';
  }
  const power = v=>v<11?String(2**v):'2'+String(v).split('').map(x=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[+x]).join('');
  function limits(){
    for(const id of ['count','bend','cap'])put(id+'Out',power(val(id)));
    const n=val('count'),k=val('bend'),z=val('cap'),m=Math.min(n,k,z);
    put('scaleC',fmt(2**(m/4),3));put('active',['N','K','ln b'].filter((_,i)=>[n,k,z][i]===m).join(' = '));
    const x=v=>76+18*v,y=v=>196-29*v;
    let s=start;
    for(let j=0;j<=6;j++){
      s+=line(76,y(j),508,y(j))+label(64,y(j)+4,power(j),'end')+label(x(4*j),221,power(4*j));
    }
    s+=label(508,247,'ln b','end');
    const path=limit=>[[x(0),y(0)],[x(limit),y(limit/4)],[x(24),y(limit/4)]];
    s+=trace(path(k),purple,3.6)+trace(path(Math.min(n,k)),green,2.5);
    s+=line(x(z),15,x(z),200,'#92929a')+dot(x(z),y(Math.min(k,z)/4),purple,6)+dot(x(z),y(m/4),green);
    get('limits').innerHTML=s+'</g>';
  }
  document.querySelectorAll('[data-case]').forEach(el=>el.addEventListener('click',()=>{
    const [m,r]=cases[Number(el.dataset.case)];
    get('mass').value=m;get('rho').value=r;profile();
  }));
  for(const id of ['rho','mass'])get(id).addEventListener('input',profile);
  for(const id of ['count','bend','cap'])get(id).addEventListener('input',limits);
  get('best').addEventListener('click',selectBest);
  get('pick').addEventListener('input',()=>pick(val('pick')/1000));
  profile();limits();
})();
