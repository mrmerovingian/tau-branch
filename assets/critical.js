(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'65');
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


  const pct=f=>fmt(f*100,2)+' %';
  const rows=window.criticalData;
  const left=56,right=505,Y=y=>228-200*y;
  const span=right-left;
  const pt=(x,y)=>x+','+y;
  function axes(names,positions){
    let s=start;
    names.forEach((k,i)=>{
      const y=Y(positions[i]);
      s+=line(left,y,right,y)+label(46,y+4,k,'end');
    });
    return s;
  }
  const x=t=>left+span*t;
  const y=c=>Y(c/3.5);
  function joint(){
    const index=val('gap'),row=rows[index], l=row.lam;
    pressed('point',index);
    put('gapOut',fmt(l,index===139?6:3));
    get('gap').setAttribute('aria-valuetext','λ = '+fmt(l,6));
    put('resultC',row.regime==='bounds'?fmt(Math.floor(row.lower*1e4)/1e4,4)+' – '+fmt(Math.ceil(row.upper*1e4)/1e4,4):fmt(row.lower,6));
    put('limitA',fmt(Math.LN2,6));
    const note=row.regime==='bounds'
      ? t('Точное значение пока неизвестно. Линии показывают численные оценки снизу и сверху.','The exact value is open. The two lines show numerical lower and upper estimates.')
      : row.regime==='plateau'
      ? t('Плато. Ослабление ограничения на приливы больше не увеличивает ведущий коэффициент.','Plateau. Increasing the tidal cap no longer increases the leading coefficient.')
      : l===0 ? t('В этой нормировке коэффициент стремится к нулю. Сама вариация может расти.','In this normalization the coefficient tends to zero. The variation itself can grow.')
      : t('Для λ ≥ 0,48 доказана точная формула. До ln 2 коэффициент ещё растёт.','An exact formula holds for λ ≥ 0.48. The coefficient still rises up to ln 2.');
    put('state',note);
    const xx=x(l);
    let s=axes(['0','1','2','3'],[0,1/3.5,2/3.5,3/3.5]);
    const points=(a,k)=>a.map(p=>pt(x(p.lam),y(p[k])));
    const low=points(rows.slice(0,97),'lower'), high=points(rows.slice(0,97),'upper');
    s+='<polygon fill="#bd9aff66" points="'+low.concat(high.slice().reverse()).join(' ')+'"/>';
    for(const f of [0,.2,.48,Math.LN2,1])s+=label(x(f),252,f===Math.LN2?'ln 2':shown(f));
    s+=label(555,252,'λ','end')+line(x(Math.LN2),17,x(Math.LN2),228,pink,1.5);
    s+=trace(high,purple,1.6)+trace(low,purple,1.6)+trace(points(rows.slice(96),'lower'),green,2.6);
    s+=line(xx,18,xx,228,'#fff8')+dot(xx,y(row.lower),'#fff',4.6);
    if(row.regime==='bounds')s+=dot(xx,y(row.upper),'#fff',4.6);
    get('jointPlot').innerHTML=s+'</g>';
  }
  function ring(){
    const M=val('mass'),rho=val('radius'),probe=get('probe');
    probe.min=rho;probe.max=2*M;
    const r=val('probe');
    put('massOut',fmt(M,2));put('radiusOut',fmt(rho,2));put('probeOut',fmt(r,4));
    const a=z=>2*(z-rho-2*rho*Math.log(z/rho)+2*rho*(1-rho/z));
    const inner=a(1),A=inner+2*(2*M-1);
    const portion=z=>Math.max(0,Math.min(1,(z<=1?a(z):inner+2*(z-1))/A));
    put('inC',pct(portion(r)));put('outer',pct(2*(2*M-1)/A));
    put('edgeA',fmt(Math.max(-Math.log(rho),Math.log(2*M)),6));
    put('ceiling',fmt(Math.sqrt(A)/rho,6));
    const X=z=>x((z-rho)/(2*M-rho));
    let s=axes(['0%','25%','50%','75%','100%'],[0,.25,.5,.75,1]);
    for(let j=0;j<=4;j++){
      const z=rho+j*(2*M-rho)/4;
      s+=label(X(z),252,fmt(z,2));
    }
    s+=label(555,252,'r','end')+line(X(1),28,X(1),228,purple,1.5);
    s+=label(X(1),18,'r = 1',X(1)>485?'end':X(1)<105?'start':'middle');
    const pts=Array.from({length:241},(_,j)=>{
       const z=rho+j*(1-rho)/240;
       return pt(X(z),Y(portion(z)));
    });
    pts.push(pt(right,Y(1)));
    s+=trace(pts,green,2.6)+line(X(r),28,X(r),228,'#fff8')+dot(X(r),Y(portion(r)),'#fff',5);
    get('ringPlot').innerHTML=s+'</g>';
  }
  get('gap').addEventListener('input',joint);
  document.querySelectorAll('[data-point]').forEach(b=>b.addEventListener('click',()=>{
    get('gap').value=b.dataset.point;joint();
  }));
  ['mass','radius','probe'].forEach(k=>get(k).addEventListener('input',ring));
  get('reset').addEventListener('click',()=>{
    get('mass').value=1;get('radius').value=.5;get('probe').value=1;ring();
  });
  joint();ring();
})();
