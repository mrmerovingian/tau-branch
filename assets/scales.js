(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'70');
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
  const data=window.scaleProfiles;
  const power=n=>[...String(n)].map(c=>c==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(c)]).join('');
  const num=x=>{
    if(x>=.001&&x<10000)return shown(+x.toPrecision(5));
    const [m,e]=x.toExponential(4).split('e');
    return shown(+m)+' × 10'+power(Number(e));
  };
  function update(){
    const p=val('gap'),i=val('cut'),k=p-6,j=i-20;
    const [q,f,F]=data[k][j],xi=fmt(i/100,2);
    pressed('preset',p);pressed('level',i);
    put('gapOut','10'+power(p));put('cutOut',xi);
    put('area',fmt(100*q,3)+' %');put('field',num(100*f)+' %');
    put('share',(100-i)+' %');put('amplitude',num(F));
    put('slope',fmt(.5-i/100,2));put('name','ξ = '+xi);
    put('text',i===50?t('При фиксированной метке ½ запись F стремится к 0,874755…','At the fixed label ½, F tends to 0.874755…'):
      i>50?t('Запись F стремится к нулю. Доля Q остаётся положительной.','F tends to zero. The fraction of Q stays positive.'):
      t('Запись F растёт без границы, хотя её доля в кольце убывает.','F grows without bound as its share in the annulus decreases.'));
    const X=j=>52+467*j/60,Y=y=>228-198*y;
    let g=start;
    for(const a of [20,35,50,65,80])g+=line(X(a-20),30,X(a-20),228)+label(X(a-20),254,fmt(a/100,2));
    for(const a of [0,25,50,75,100])g+=line(52,Y(a/100),519,Y(a/100))+label(42,Y(a/100)+5,a,'end');
    g+=label(544,254,'ξ')+line(X(j),20,X(j),228,'#999');
    for(const [col,a] of [[purple,0],[green,1]]){
      g+=trace(data[k].map((d,h)=>X(h)+','+Y(d[a])),col)+dot(X(j),Y(data[k][j][a]),col);
    }
    get('plot').innerHTML=g+'</g>';
    const A=h=>52+467*h/42,B=z=>130-6.75*z;
    g=start;
    for(const h of [6,12,24,36,48])g+=line(A(h-6),25,A(h-6),235)+label(A(h-6),255,h);
    for(const z of [-15,-10,-5,0,5,10,15])g+=line(52,B(z),519,B(z),z===0?'#777':grey)+label(42,B(z)+4,shown(z),'end');
    g+=label(544,255,'p')+line(A(k),18,A(k),235,'#999');
    for(const [l,col] of [[25,pink],[50,'#a3a3a3'],[75,purple],[i,green]]){
      if(l===i&&col!==green)continue;
      const pts=data.map((row,h)=>A(h)+','+B(Math.log10(row[l-20][2])));
      g+=trace(pts,col,col===green?2.8:1.6);
    }
    get('growth').innerHTML=g+dot(A(k),B(Math.log10(F)),green)+'</g>';
  }
  for(const [key,attr] of [['gap','preset'],['cut','level']]){
    get(key).addEventListener('input',update);
    document.querySelectorAll('[data-'+attr+']').forEach(b=>b.addEventListener('click',()=>{
      get(key).value=b.dataset[attr];update();
    }));
  }
  update();
})();
