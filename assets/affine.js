(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'77');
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


  const d=window.affine77,blue='#7bafff';
  function input(k,f){const n=val(k);put(k+'Out',f(n));pressed(k,n);return n;}
  function series(draw,n,dx=0){
    return Array.from({length:n},(_,i)=>draw(i+dx).join(','));
  }
  function grid(X,Y,x,y,xname){
    let a=start;
    for(const b of y)a+=line(62,Y(b),529,Y(b))+label(50,Y(b)+5,shown(b),'end');
    for(const v of x)a+=label(X(v),252,shown(v));
    return a+label(549,252,xname,'end');
  }
  function bound(){
    const j=input('past',i=>shown(d.radii[3*i][0]));
    const n=input('grade',i=>shown(d.radii[i][1]));
    const row=d.radii[3*j+n],x=row[0],B=row[6],b=row[7];
    const X=q=>66+448*q,Y=q=>221-(q-.87)*230;
    let a=grid(X,Y,[0,.25,.5,.75,1],[1,1.25,1.5,1.75],'x');
    const pts=series(i=>[X(i/160),Y(Math.sqrt(3/(1+i/160+(i/160)**2)))],161);
    a+='<polygon points="66,7 514,7 '+pts.slice().reverse().join(' ')+'" fill="'+blue+'" opacity=".10"/>';
    a+=trace(pts,blue,2.8)+line(X(x),Y(B),X(x),225,'#eee',1.35);
    for(let k=n;k<d.radii.length;k+=3){
       const r=d.radii[k];a+=dot(X(r[0]),Y(r[7]),green,k===3*j+n?6:3.6);
    }
    get('bound').innerHTML=a+'</g>';
    put('scale',x===1?'P / L = ∞':'P / L ≈ '+fmt(x/(1-x),3));
    put('top',fmt(B,6));put('sphere',fmt(b,6));
    put('edge',x===1?t('Полный прошлый луч. Для захваченной сферы при этих условиях путь к большему радиусу исключён.','Past-complete ray. Under these assumptions the trapped sphere cannot reach any larger sphere.'):
     t('При таком x существуют решения с доступом из захвата к регулярному расширяющемуся будущему. Грань можно приблизить сколь угодно точно.',
       'At this x some solutions admit a path from trapping to regular future infinity. The bound can be approached arbitrarily closely.'));
  }
  function growth(){
    const selected=d.cases[input('pulse',i=>shown(d.cases[i].eps))];
    const j=input('moment',i=>fmt(1+i/16,4));
    const path=selected.path,[u,r,s,du,dv]=path[j];
    const X=a=>67+448*(a-1)/8,Y=r=>219-98*(r-1);
    let a=grid(X,Y,[1,3,5,7,9],[1,1.5,2,2.5,3],'u');
    a+=trace(path.map(([v],i)=>[X(v),Y(d.limit[i])].join(',')),purple,2.3);
    a+=trace(path.map(([v,b])=>[X(v),Y(b)].join(',')),pink,2.7);
    a+=trace(path.map(([v,b,c])=>[X(v),Y(c)].join(',')),green,2.7);
    a+=line(X(u),17,X(u),222,'#aaa')+dot(X(u),Y(r),pink)+dot(X(u),Y(s),green);
    get('rays').innerHTML=a+'</g>';
    put('frame','u = '+fmt(u,4));put('low',fmt(r,6));put('high',fmt(s,6));
    const region=du>0&&dv>0?t('оба фронта расширяются','both fronts expand'):du<0&&dv<0?t('оба фронта сжимаются','both fronts contract'):t('знаки различны','opposite signs');
    put('sign',t('На зелёной линии ','On the green curve ')+region+'.  ∂ᵤr = '+fmt(du,5)+',  ∂ᵥr = '+fmt(dv,5)+'.');
  }
  function flux(){
    const k=input('power',k=>'2⁻'+String(k).replace(/./g,n=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[+n]));
    const X=n=>66+448*(n-3)/17,Y=p=>181-7.6*p;
    let a=grid(X,Y,[3,6,9,12,15,18,20],[-5,0,5,10,15,20],'k');
    for(const [idx,color] of [[4,pink],[3,green],[5,blue]]){
      const points=d.flux.map((r,j)=>r[idx]>0?[X(j+3),Y(Math.log2(r[idx]))].join(','):null).filter(Boolean);
      a+=trace(points,color,2.5);
    }
    const row=d.flux[k-3];
    a+=line(X(k),12,X(k),222,'#eee')+dot(X(k),Y(k),green,5);
    get('flux').innerHTML=a+'</g>';
    put('width','k = '+k+' · τ = 2⁻ᵏ');
    put('peak',shown(row[3]));put('product',fmt(row[7],8));
  }
  for(const [k,run] of Object.entries({past:bound,grade:bound,pulse:growth,moment:growth,power:flux})){
    get(k).addEventListener('input',run);
    document.querySelectorAll('[data-'+k+']').forEach(b=>b.addEventListener('click',()=>{
      get(k).value=b.dataset[k];run();
    }));
  }
  bound();growth();flux();
})();
