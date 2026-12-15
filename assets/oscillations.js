(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'68');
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



  const {caps,cells}=window.oscillationsData;
  const parameters={gap:2,width:4,amp:2};
  const sci=v=>{
    const [m,e]=v.toExponential(3).split('e');
    const power=[...String(Number(e))].map(c=>c==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]).join('');
    return shown(Number(m))+' × 10'+power;
  };
  const number=v=>v.toLocaleString(ru?'ru-RU':'en-US');

  function cap(){
    const tick=val('limit'),row=caps[tick-12];
    const X=x=>45+490*(x-1)/9,Y=y=>230-205*y;
    let g=start;
    for(const x of [1,2,4,6,8,10])g+=line(X(x),20,X(x),230)+label(X(x),253,x);
    for(const y of [0,.25,.5,.75,1])g+=line(45,Y(y),535,Y(y))+label(38,Y(y)+5,Math.round(y*100),'end');
    g+=label(20,14,'%')+label(549,231,'G');
    g+='<rect x="45" y="25" width="'+(X(4/3)-45)+'" height="205" fill="'+pink+'" opacity=".2"/>';
    g+=line(45,230,X(4/3),230,pink,3)+trace(caps.slice(4).map(r=>X(r.cap)+','+Y(r.ratio)),green,2.8);
    g+=line(X(row.cap),25,X(row.cap),230,'#e1e0e6',1.2)+dot(X(row.cap),Y(row.ratio),row.empty?pink:green,5.8);
    get('capPlot').innerHTML=g+'</g>';
    put('limitOut',tick===16?'4/3':fmt(row.cap,3));
    put('square',fmt(100*row.ratio,2)+' %');
    put('field',fmt(100*Math.sqrt(row.ratio),2)+' %');
    put('explain',row.empty?
      t('При G ≤ 4/3 заданной энергии недостаточно для этих начальных данных. Измерения нет.','At G ≤ 4/3 the specified energy cannot support these data. There is no measurement.'):
      t('При таком ограничении остаётся '+fmt(100*Math.sqrt(row.ratio),2)+' % предельной вариации поля без ограничения G.','The limiting variation is '+fmt(100*Math.sqrt(row.ratio),2)+'% of the value without a cap G.'));
    pressed('limit',tick);
  }

  function cell(){
    const {gap,width,amp}=parameters;
    const row=cells.find(r=>r.power===gap&&r.width===width&&r.amplitude===amp);
    const X=s=>284+418*s, Y=v=>127-100*v;
    let g=start;
    for(const s of [-.5,-.25,0,.25,.5])g+=line(X(s),23,X(s),232)+label(X(s),255,shown(s));
    for(const v of [-1,0,1])g+=line(36,Y(v),536,Y(v),v?grey:'#777')+label(27,Y(v)+4,shown(v),'end');
    const U=[],H=[];
    for(let i=-240;i<=240;i++){
      const s=i/400,z=4*(.5-Math.abs(s));
      const y=z<=0?0:z>=1?1:1/(1+Math.exp(1/z-1/(1-z)));
      const dy=z<=0||z>=1?0:-Math.sign(s)*y*(1-y)*(1/z**2+1/(1-z)**2)/2;
      U.push(X(s)+','+Y(y));
      H.push(X(s)+','+Y(dy));
    }
    g+=trace(U,green,2.5)+trace(H,purple,2.5)+label(550,255,'s');
    g+=label(284,18,'U = '+row.u);
    get('cellPlot').innerHTML=g+'</g>';
    put('count',number(row.count));
    put('span',sci(row.span));
    put('slope',sci(row.slope));
    put('integral',number(row.variation));
    put('info',t('Приращение массы на кольце равно ','Mass increases across the annulus by ')+fmt(row.mass,6)+
      t('. Собственная энергия лежит в интервале от ','. The proper energy lies between ')+
      fmt(Math.floor(row.energyMin*1e7)/1e7,7)+t(' до ',' and ')+fmt(Math.ceil(row.energyMax*1e7)/1e7,7)+'.');
    Object.entries(parameters).forEach(([key,v])=>pressed(key,v));
  }
  for(const key of ['limit',...Object.keys(parameters)]){
    document.querySelectorAll('[data-'+key+']').forEach(b=>b.addEventListener('click',()=>{
      if(key==='limit'){get('limit').value=b.dataset.limit;cap();}
      else{parameters[key]=Number(b.dataset[key]);cell();}
    }));
  }
  get('limit').addEventListener('input',cap);
  cap();
  cell();
})();
