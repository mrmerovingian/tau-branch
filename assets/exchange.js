(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'72');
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
  function parameter(k){
    const x=val(k)/100;
    put(k+'Out',fmt(x,2));
    pressed(k,val(k));
    return x;
  }
  function gate(){
    const m=parameter('amplitude'),samples=[[0,0]];
    const N=4096;
    let D=0, S=0;
    for(let i=1;i<=N;i++){
      const x=(i-.5)/N,u=m*Math.exp(4-1/(x*(1-x)));
      D+=u/Math.sqrt(1-u*u)/N;
      S+=Math.SQRT2/Math.sqrt(1-u*u)/N;
      if(i%16===0)samples.push([i/N,D]);
    }
    const q=parameter('width'),y=q*D/S;
    put('mark','m = '+fmt(m,2));put('memory',y?'Y / S = ±'+fmt(y,5):'Y = 0');
    put('upper',fmt(y,5));put('lower',fmt(-y,5));
    const ymax=Math.max(.1,Math.ceil(D*10)/10);
    const X=x=>116+350*x,Y=y=>130-102*y/ymax;
    let art=start;
    for(const x of [0,.25,.5,.75,1])art+=line(X(x),20,X(x),232)+label(X(x),256,shown(x));
    for(const y of [-ymax,0,ymax])art+=line(65,Y(y),520,Y(y))+label(54,Y(y)+5,fmt(y,1),'end');
    art+=label(537,256,'X');
    const path=[[-.145,0],...samples,[1.15,D]];
    for(const s of [1,-1]){
      const c=s===1?green:pink;
      art+=trace(path.map(([x,y])=>X(x)+','+Y(s*y)),c,2.6)+dot(X(1.15),Y(s*D),c,5);
    }
    get('plot').innerHTML=art+'</g>';
    put('amp','±'+fmt(D,5));put('gap',fmt(2*D,5));put('share',fmt(m*m*50,2)+' %');
  }
  function turn(){
    const d=parameter('fraction'),g=x=>2*Math.sin(Math.asin(x)/2);
    const X=x=>65+448*x,Y=y=>230-140*y;
    let art=start;
    for(const x of [0,.25,.5,.75,1])art+=line(X(x),20,X(x),230)+label(X(x),256,shown(x));
    for(const y of [0,.5,1,1.5])art+=line(65,Y(y),513,Y(y))+label(54,Y(y)+5,shown(y),'end');
    const samples=Array.from({length:251},(_,i)=>Math.sin(Math.PI*i/500));
    art+=label(539,256,'d')+line(X(d),Y(g(d)),X(d),230,purple,2)+line(65,Y(g(d)),X(d),Y(g(d)),purple,1);
    art+=trace(samples.map(x=>X(x)+','+Y(g(x))),green,2.6)+dot(X(d),Y(g(d)),'white',5.5);
    get('angle').innerHTML=art+'</g>';
    put('part',fmt(d,2));put('price',fmt(g(d),5));
  }
  function threshold(){
    const l=parameter('lambda'),X=x=>43+474*x;
    let art=start;
    for(const [a,b,c] of [[0,.5,purple],[.5,.75,pink],[.75,1,green]])art+=line(X(a)+1,60,X(b)-1,60,c,9);
    for(const x of [0,.25,.5,.75,1])art+=line(X(x),68,X(x),78)+label(X(x),101,shown(x));
    art+=line(X(l),36,X(l),73,'white',1.7)+dot(X(l),60,'white',5)+label(X(l),26,'λ = '+fmt(l,2));
    get('bar').innerHTML=art+'</g>';
    put('power',l===.5?'1':'n ^ ('+fmt(l-.5,2)+')');
    put('ratio',fmt(l-.75,2));
    const msg=l>.75?t('Оба интеграла сохраняют общий знак.','Both integrals keep a common sign.'):
      t('Можно подобрать данные, при которых оба интеграла в точности равны нулю.','There are data for which both signed integrals vanish exactly.');
    put('state',msg+' '+(l>.5?t('Полная вариация при этом растёт без ограничения.','Total variation still grows without bound.'):l===.5?t('Полная вариация остаётся порядка единицы.','Total variation stays of order one.'):t('Полная вариация стремится к нулю.','Total variation tends to zero.')));
  }
  for(const [k,update] of Object.entries({amplitude:gate,width:gate,fraction:turn,lambda:threshold})){
    get(k).addEventListener('input',update);
    document.querySelectorAll('[data-'+k+']').forEach(b=>b.addEventListener('click',()=>{
      get(k).value=b.dataset[k];update();
    }));
    update();
  }
})();
