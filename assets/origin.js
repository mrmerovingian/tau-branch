(() => {
  'use strict';
  const samples = window.origin58;
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'58');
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



  const mode={vacuum:0,phase:0,offset:0};
  function diagram(key,data,ref,i,base,ink,digits) {
    const high=ref+(ref-base)*.12, X=k=>83+439*k/(data.length-1);
    const Y=z=>198-165*(z-base)/(high-base);
    let s=start;
    for(let k=0;k<=4;k++){
      const z=base+k*(high-base)/4;
      s+=line(83,Y(z),522,Y(z))+label(72,Y(z)+5,fmt(z,digits),'end');
    }
    s+=line(83,Y(ref),522,Y(ref),purple,2);
    s+=line(X(i),Y(data[i][1]),X(i),198,'#8e8e9a');
    s+=trace(data.map((p,k)=>[X(k),Y(p[1])]),ink,2.4);
    data.forEach(([v,z],k)=>{
      s+=dot(X(k),Y(z),i===k?'white':ink,i===k?7:4)+label(X(k),228,v);
    });
    get(key).innerHTML=s+'</g>';
  }
  function slice(){
    const falling=mode.phase, c=falling?pink:green;
    const ring=(x,y,r,ink)=>'<ellipse cx="'+x+'" cy="'+y+'" rx="'+.33*r+'" ry="'+r+'" stroke="'+ink+'" stroke-width="2" fill="'+ink+'" fill-opacity=".06"/>';
    let s=start;
    const arrow=(x1,x2,ink)=>{
      const tip=x2-10*Math.sign(x2-x1);
      return line(x1,119,x2,119,ink,2)+line(tip,113,x2,119,ink,2)+line(tip,125,x2,119,ink,2);
    };
    const outer=falling?33:78;
    s+=line(26,119,534,119)+ring(94,119,33,pink)+ring(280,119,56,'white')+ring(466,119,outer,c);
    s+=arrow(243,127,pink)+arrow(317,423,c);
    s+=label(94,31,t('Внутрь','Ingoing'))+label(280,31,t('Сфера','Sphere'))+label(466,31,t('Наружу','Outgoing'));
    s+=label(94,224,'∂ᵤr < 0')+label(280,224,t('Радиус r','Radius r'))+label(466,224,falling?'∂ᵥr < 0':'∂ᵥr > 0');
    get('slice').innerHTML=s+'</g>';
    put('capTitle',falling?t('Захваченная сфера','Trapped sphere'):t('Нормальная сфера','Normal sphere'));
    put('capHint',t('На краях показан радиус сферы через малый промежуток времени вдоль каждого луча. Масштаб условный.','The outer ellipses show the sphere radius after a short step along each light ray. Sizes are illustrative.'));
    put('cap',mode.vacuum?t('При Λ > 0 выбран бесконечно длинный внешний участок с конечным предельным радиусом и веществом. Наличие горизонта событий здесь не установлено.','For Λ > 0 the outer end is infinitely long, contains matter and approaches a finite radius. An event horizon is not established here.'):t('При Λ = 0 вдали от центра пространство асимптотически плоское. Возникновение захваченной сферы в этом решении влечёт существование чёрной дыры.','For Λ = 0 the data are asymptotically flat. Formation of a trapped sphere in this solution implies the existence of a black hole.'));
  }
  function render(){
    Object.entries(mode).forEach(([key,num])=>pressed(key,num));
    const p=val('radius'),i=val('step')-2,lam=mode.vacuum/2;
    const subset=samples.series.filter(row=>row[0]===lam&&row[1]===[.5,2/3,.9][p]);
    const row=subset[i];
    put('radiusOut',[t('0,5','0.5'),'2 / 3',t('0,9','0.9')][p]);
    put('stepOut',row[2]);
    put('ratioC',fmt(row[9],6));put('limitA',fmt(row[10],6));
    put('logb',fmt(row[8],3));put('total',fmt(row[6],5));
    put('turnC',fmt(row[11],7));put('timeA',fmt(row[13],7));
    diagram('series',subset.map(q=>[q[2],q[9]]),row[10],i,subset[0][9]-.015,green,3);
    put('short',t('Расчёт ниже предела на ','The computed ratio is ')+fmt(100*(1-row[9]/row[10]),4)+t(' %. Формула описывает рост при больших b. Точный максимум при конечном b неизвестен.','% below the limit. The formula describes growth for large b. The exact maximum at finite b is unknown.'));
    slice();
    const rays=samples.rays.filter(q=>q[1]===1+mode.offset/2);
    const j=val('eps')-5,v=rays[j];
    put('epsOut','1 / '+2**v[0]);put('corner',fmt(v[3],6));put('rayLimitA',fmt(v[4],6));
    diagram('rays',rays.map(q=>[q[0],q[3]]),v[4],j,0,pink,2);
  }
  for(const name in mode)document.querySelectorAll('[data-'+name+']').forEach(b=>b.addEventListener('click',()=>{mode[name]=Number(b.dataset[name]);render();}));
  ['radius','step','eps'].forEach(k=>get(k).addEventListener('input',render));
  render();
})();
