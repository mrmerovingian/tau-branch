(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'69');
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



  const data=window.logTerms;
  const power=n=>[...String(n)].map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(c)]).join('');
  let mode='critical';
  const formatSmall=x=>{
    const [m,e]=x.toExponential(3).split('e');
    return shown(+m)+' × 10⁻'+power(-Number(e));
  };
  const names={
    critical:t('Критический режим','Critical regime'),
    balance:t('Сопоставимые вклады','Comparable terms'),
    power:t('Преобладает сдвиг горизонта','Horizon shift dominates')
  };
  function update(){
    const p=val('gap'),rows=data[mode],k=p-6;
    pressed('mode',mode);
    pressed('preset',p);
    put('regime',names[mode]);
    put('gapOut','10⁻'+power(p));
    const scale=mode==='power'?'√ε':'√κ ln(1/κ)';
    const limits=mode==='power'?[4/Math.sqrt(3),0]:[mode==='balance'?4/Math.sqrt(3):0,data.C/2];
    put('unit',t('Делитель  ','Divisor  ')+scale);
    put('limit',fmt(limits[0]+limits[1],6));
    const [a,b,f]=rows[k];
    put('geo',formatSmall(a*f));
    put('transfer',formatSmall(b*f));
    put('value',fmt(a+b,6));
    put('text',mode==='critical'?
      t('Логарифм определяет главный член. После деления на √κ весь дефицит растёт без границы.',
        'The logarithm sets the leading term. Dividing the deficit by √κ gives an unbounded result.'):
      mode==='balance'?
      t('Оба вклада сохраняются в пределе. К коэффициенту переноса добавляется 4/√3.',
        'Both terms survive in the limit. The geometric shift adds 4/√3 to the transport coefficient.'):
      t('После деления на √ε вклад переноса стремится к нулю. Остаётся геометрический коэффициент 4/√3.',
        'After division by √ε the transport term tends to zero. The geometric coefficient 4/√3 remains.'));
    const max=mode==='balance'?8:mode==='critical'?5:3;
    const X=i=>42+486*i/90,Y=y=>232-199*y/max;
    let g=start;
    for(const i of [0,18,42,66,90])g+=line(X(i),24,X(i),232)+label(X(i),254,i+6);
    for(let i=0;i<=max;i+=max===8?2:1)g+=line(42,Y(i),528,Y(i))+label(28,Y(i)+4,i);
    g+=label(550,254,'p');
    const sum=limits[0]+limits[1];
    g+='<path d="M42 '+Y(sum)+' H528" stroke="#999" stroke-dasharray="5 4"/>';
    for(const [col,fn] of [[purple,r=>r[0]],[green,r=>r[1]],['white',r=>r[0]+r[1]]]){
      g+=trace(rows.map((r,i)=>X(i)+','+Y(fn(r))),col);
    }
    g+=line(X(k),19,X(k),232,'#a0a0a8');
    for(const [col,y] of [[purple,a],[green,b],['white',a+b]])g+=dot(X(k),Y(y),col);
    get('plot').innerHTML=g+'</g>';
  }
  document.querySelectorAll('[data-mode]').forEach(b=>b.addEventListener('click',()=>{mode=b.dataset.mode;update();}));
  document.querySelectorAll('[data-preset]').forEach(b=>b.addEventListener('click',()=>{get('gap').value=b.dataset.preset;update();}));
  get('gap').addEventListener('input',update);
  update();
})();
