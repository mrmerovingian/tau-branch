(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'71');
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
  const pct=x=>fmt(100*x,2)+' %';
  const prob=x=>(1+Math.sin(Math.min(Math.PI/2,2*x)))/2;
  const G=N=>Math.log(N)/2-(1-N**-2)/4;
  const left=(r,N)=>-Math.log(r)/2-(1-r*r)/(4*N*N);
  function bounds(L,lam,a,g){
    const w=Math.max(0,lam-a),u=Math.min(L*w,Math.LN2);
    const exact=prob(g*Math.max(0,w+(Math.expm1(u)-2*u)/L));
    const h=Math.max(0,w-Math.log(2*L)/(2*L));
    const top=Math.max(0,h-Math.log1p(Math.exp(-2*a*L)/(2*L))/(2*L));
    const low=prob(Math.min(g,h?Math.PI/(4*h):g)*Math.max(0,h-1/(2*L)));
    return [exact,low,Math.min(exact,prob(g*top)),prob(g*w)];
  }
  function read(){
    const L=2**val('scale'),lam=val('tail')/100,a=val('noise')/1000,gain=val('gain')/4;
    const calc=l=>bounds(L,l,a,gain*Math.PI);
    const [exact,lo,hi,limit]=calc(lam);
    for(const k of ['scale','tail','noise','gain'])pressed(k,val(k));
    put('scaleOut',L);put('tailOut',fmt(lam,2));put('noiseOut',shown(a));put('gainOut',shown(gain)+'π');
    put('exact',pct(exact));put('limit',pct(limit));
    put('lo',pct(lo));put('hi',pct(hi));
    const X=l=>52+467*(l-.05)/.90,Y=y=>228-386*(y-.5);
    let gr=start;
    for(const a of [.05,.25,.5,.75,.95])gr+=line(X(a),30,X(a),228)+label(X(a),254,fmt(a,2));
    for(const a of [50,60,70,80,90,100])gr+=line(52,Y(a/100),519,Y(a/100))+label(42,Y(a/100)+5,a,'end');
    gr+=label(544,254,'λ');
    const rows=Array.from({length:361},(_,j)=>.05+j/400);
    const pts=i=>rows.map(r=>X(r)+','+Y(calc(r)[i]));
    gr+='<polygon points="'+pts(1).concat(pts(2).reverse()).join(' ')+'" fill="'+green+'" opacity=".27"/>';
    gr+=trace(pts(0),purple,2.6)+trace(pts(1),green,1.6)+trace(pts(2),green,1.6);
    gr+=line(X(lam),18,X(lam),228,'#bbb');
    for(const [y,col] of [[exact,purple],[lo,green],[hi,green]])gr+=dot(X(lam),Y(y),col);
    get('plot').innerHTML=gr+'</g>';
  }
  function clock(){
    const r=val('depth')/100,N=val('mass')/10;
    const right=G(N),l=left(r,N);
    let a=.0001,b=1;
    for(let i=0;i<60;i++){
      const c=(a+b)/2;
      if(left(c,N)>right)a=c;else b=c;
    }
    const root=(a+b)/2;
    for(const k of ['depth','mass'])pressed(k,val(k));
    put('depthOut',fmt(r,2));put('massOut',fmt(N,1));
    put('cost',fmt(right,6));put('critical',fmt(root,6));
    put('value',fmt(l,6));put('balance',l>right?'L₋ > G':l<right?'L₋ < G':'L₋ = G');
    put('text',l>right?
      t('Разность двух идеальных отсчётов сохраняет знак. Её модуль растёт как √n.','The difference of two ideal readings retains the sign. Its magnitude grows as √n.'):
      l<right?t('В этом режиме есть примеры с нулевой разностью для обоих знаков. Другие профили могут дать ненулевой ответ.','In this regime some examples have zero difference for both signs. Other profiles can yield nonzero readings.'):
      t('Граничный случай остаётся открытым.','The boundary case remains open.'));
    const X=x=>52+467*(x-.1)/.9,Y=y=>228-190*y/1.2;
    let gr=start;
    for(const a of [.1,.3,.5,.7,.9])gr+=line(X(a),32,X(a),228)+label(X(a),254,fmt(a,1));
    for(const z of [0,.3,.6,.9,1.2])gr+=line(52,Y(z),519,Y(z))+label(42,Y(z)+5,fmt(z,1),'end');
    gr+=label(541,254,'ρ')+line(X(root),26,X(root),228,'#666',1.6);
    gr+=trace(Array.from({length:181},(_,i)=>X(.1+i/200)+','+Y(left(.1+i/200,N))),green,2.4);
    gr+=line(52,Y(right),519,Y(right),pink,2)+line(X(r),20,X(r),228,'#ddd');
    gr+=dot(X(r),Y(l),green)+dot(X(r),Y(right),pink)+dot(X(root),Y(right),'white',3.5);
    get('clock').innerHTML=gr+'</g>';
  }
  for(const k of ['tail','scale','noise','gain','mass','depth']){
    const update=['mass','depth'].includes(k)?clock:read;
    get(k).addEventListener('input',update);
    document.querySelectorAll('[data-'+k+']').forEach(b=>b.addEventListener('click',()=>{
      get(k).value=b.dataset[k];update();
    }));
  }
  read();clock();
})();
