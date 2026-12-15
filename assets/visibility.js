(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'73');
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

  const polygon=(points,c)=>'<polygon fill="'+c+'" fill-opacity=".105" points="'+points.join(' ')+'"/>';
  // (L13)–(L14). Average the solid angle on shells about each source.
  const d=1/50, D=2*Math.PI/3;
  const shells=Array.from({length:512},(_,j)=>{
    const x=(j+.5)/512,r=x*d/4,s=Math.sin(r);
    return [Math.cos(r),s,s*s*Math.exp(-1/(1-x*x))];
  });
  function fraction(alpha){
    if(alpha<=D-d/4)return 1;
    if(alpha>=D+d/4)return 0;
    const c=Math.cos(alpha),s=Math.sin(alpha),b=Math.cos(D);
    let part=0,total=0;
    for(const [cr,sr,w] of shells){
      part+=w*Math.max(0,Math.min(1,(1-(b-c*cr)/(s*sr))*.5));
      total+=w;
    }
    return part/total;
  }
  const profile=Array.from({length:241},(_,j)=>{
    const z=(j-120)/40,A=fraction(D+(z-2)*d),B=fraction(D+(z+2)*d);
    return [z,A,B,(A-B)**2/4];
  });
  function signal(){
    const i=val('offset'),[z,A,B,mark]=profile[i+120];
    put('offsetOut',fmt(z,3)); pressed('offset',i);
    put('fractions',fmt(A,4)+' / '+fmt(B,4));
    const rounded=mark>0 && mark<.000005 ? shown(mark.toExponential(2)) : fmt(mark,5);
    put('record',mark?'±'+rounded:'0');
    put('case',mark>0?t('Знаки различимы в главном порядке.','The signs are distinguishable at leading order.'):
      A===1?t('Оба вклада полностью компенсируются в главном порядке. Высшие порядки требуют отдельной проверки.','Both contributions cancel at leading order. Higher orders require a separate check.'):
      t('Оба источника вне области интегрирования. Главный член равен нулю.','Both sources lie outside the integration region. The leading term vanishes.'));
    const X=x=>292+74*x,Y=y=>130-358*y;
    let art=start;
    for(const x of [-3,-2,-1,0,1,2,3])art+=line(X(x),17,X(x),234)+label(X(x),256,shown(x));
    for(const y of [-.25,0,.25])art+=line(70,Y(y),514,Y(y))+label(58,Y(y)+5,shown(y),'end');
    art+=label(540,256,'z')+line(X(z),16,X(z),234,purple,1.7);
    for(const s of [1,-1]){
      const c=s===1?green:pink;
      art+=trace(profile.map(([x,,,y])=>X(x)+','+Y(s*y)),c,2.7)+dot(X(z),Y(s*mark),mark?c:'white',5.5);
    }
    get('plot').innerHTML=art+'</g>';
  }
  function poles(){
    const c=val('angle'),u=val('extra'),e=-Math.abs(c-90)-u,rad=Math.PI/180;
    const n=u?0:c===90?2:1;
    put('angleOut',c+'°');put('extraOut',u+'°');put('eta','η₀ = '+shown(e)+'°');
    pressed('angle',c);pressed('extra',u);put('count',n);
    put('area',fmt((Math.sin(c*rad)/Math.cos(e*rad))**2,4));
    const q=Math.cos(e*rad)/Math.tan(c*rad);
    const expansion=x=>fmt(Math.abs(x)<1e-12?0:x,3);
    put('reach','θ₊ / H = '+expansion(2*(Math.sin(e*rad)+q))+'  ·  θ₋ / H = '+expansion(2*(Math.sin(e*rad)-q))+'. '+
      (n===0?t('До каждой точки можно добраться медленнее света.','Every point is reachable at less than light speed.'):
       n===1?t('Только дальний полюс требует движения со скоростью света.','Only the far pole requires travel at light speed.'):
         t('Оба полюса достижимы только светом.','Both poles can be reached only by light.')));
    const X=x=>135+290*x/180,Y=y=>15+(90-y)*290/180;
    const p=(x,y)=>X(x)+','+Y(y);
    const l=e+c,r=e+180-c;
    let art=start+polygon([p(c,e),p(0,l),p(0,90),p(180,90),p(180,r)],green);
    for(const x of [0,90,180])art+=line(X(x),15,X(x),305)+label(X(x),326,x+'°');
    for(const y of [-90,0,90])art+=line(135,Y(y),425,Y(y),y===90?green:grey,y===90?2.5:1)+label(119,Y(y)+5,shown(y)+'°','end');
    art+=label(452,21,'ℐ⁺')+label(476,326,'χ')+label(59,164,'η');
    art+=line(X(c),Y(e),135,Y(l),purple,2.4)+line(X(c),Y(e),425,Y(r),pink,2.4);
    for(const [x,v,col] of [[135,l,purple],[425,r,pink]])art+=dot(x,Y(v),v===90?'white':col,v===90?6:4);
    art+=dot(X(c),Y(e),'white',5.5)+label(X(c),Y(e)-16,'S');
    get('cone').innerHTML=art+'</g>';
  }
  // (A3), Kottler radii in mass units. X(infinity) = 0.
  const rb=2.0392613197390953,rc=13.57081347155983,ri=2.1524423093420382;
  const Fp=r=>2/(r*r)-r/108,kc=-Fp(rc)/2;
  const tortoise=r=>[rb,rc,-rb-rc].reduce((v,z)=>v+Math.log(Math.abs(r-z))/Fp(z),0);
  function vacuum(){
    const R=val('edge')/100,h=tortoise(R),a=Math.exp(-kc*h),b=1/a;
    let lo=rb,hi=rc;
    for(let j=0;j<60;j++){
      const m=(lo+hi)/2;
      if(tortoise(m)<-h)lo=m;else hi=m;
    }
    put('edgeOut',fmt(R,2));pressed('edge',val('edge'));
    put('radius',fmt(lo,5));put('gap',fmt(lo-ri,5));
    const X=x=>322+135*x,Y=y=>237-135*y;
    const x=(a-b)/2,y=(a+b)/2;
    const past=[[X(-b),Y(0)],[X(x),Y(y)],[X(a),Y(0)]];
    let art=start+polygon(past,purple)+line(39,237,523,237)+trace(past,purple,2.5);
    art+=trace(Array.from({length:241},(_,i)=>{
      const z=(i-120)/100;
      return X(z)+','+Y(Math.hypot(1,z));
    }),green,2.6);
    art+=dot(X(x),Y(y),'white',5.5)+label(X(x),Y(y)-18,'P')+label(508,33,'ℐ⁺');
    art+=dot(X(-b),237,purple,5)+dot(X(a),237,purple,5)+label(X(-b),264,'r₂')+label(X(a),264,'R₀');
    art+=label(X(x),183,'M = 1')+label(45,264,'Σ');
    get('triangle').innerHTML=art+'</g>';
  }
  for(const [k,update] of Object.entries({offset:signal,angle:poles,extra:poles,edge:vacuum})){
    get(k).addEventListener('input',update);
    document.querySelectorAll('[data-'+k+']').forEach(b=>b.addEventListener('click',()=>{
      get(k).value=b.dataset[k];update();
    }));
  }
  signal();poles();vacuum();
})();
