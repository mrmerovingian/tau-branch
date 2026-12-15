(() => {
  'use strict';
  const [rows, samples] = window.finite60;
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'60');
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
  const mode={branch:0, view:0};
  function growth(i) {
    const x=j=>56+46*j,y=z=>206-28*Math.log2(z/2);
    let s=start;
    for(const k of [2,4,8,16,32,64,128])s+=line(56,y(k),516,y(k))+label(45,y(k)+5,k,'end');
    for(let j=0;j<=10;j+=2)s+=label(x(j),230,4*2**j);
    s+=label(542,230,'n')+line(x(i),17,x(i),206,'#8b8b98');
    for(const br of [1-mode.branch,mode.branch]){
      const color=br?purple:green;
      const pts=rows.filter(q=>q[0]===br).map((q,j)=>[x(j),y(q[11])]);
      s+=trace(pts,color,br===mode.branch?3:1.5);
      pts.forEach(([a,b],j)=>{s+=dot(a,b,color,i===j&&br===mode.branch?7:3.5);});
    }
    get('series').innerHTML=s+'</g>';
  }
  function profile(i,q) {
    const d=mode.view;
    const data=d?samples[i+1]:samples[0].map(g=>g*(1-q[1]**-6));
    const y=z=>d?207-31*z:115-89*z;
    let s=start;
    for(const k of (d?[0,2,4,6]:[-1,0,1]))s+=line(55,y(k),510,y(k))+label(42,y(k)+4,shown(k),'end');
    for(let j=0;j<=5;j++)s+=label(55+91*j,230,shown(j/5));
    s+=trace(data.map((z,j)=>[55+.91*j,y(z)]),d?pink:green,2.5);
    get('profile').innerHTML=s+'</g>';
    put('axis', d?t('Плотность D₀','Density D₀'):t('Наклон T′','Slope T′'));
    put('number','n = '+q[1]);
    put('caption',d?t('Положение x / d. Два пика приходятся на противоположные наклоны среза. Показана каждая восьмая точка расчёта.','Position x / d. Two peaks coincide with opposite slopes of the slice. Every eighth grid point is shown.'):t('Положение x / d. На площадках |T′| = 1 − n⁻⁶. Разница со световым наклоном слишком мала для этой шкалы.','Position x / d. On the plateaux |T′| = 1 − n⁻⁶. The gap to a lightlike slope is too small to see at this scale.'));
  }
  function render() {
    const i=val('power')-2, j=i+11*mode.branch,q=rows[j];
    for (const key in mode)pressed(key,mode[key]);
    put('powerOut',q[1]);put('field',fmt(q[11],4));put('budget',fmt(q[10],5));
    put('tide',fmt(q[12],2));put('shift','+'+fmt(q[13],3));
    put('period',fmt(q[7],9));put('peak',fmt(q[8],6));
    put('explain',mode.branch?t('При c = n⁻¹⁄⁴ энергия убывает как 1 / √n. Изменение поля растёт как n¹⁄⁴.','With c = n⁻¹⁄⁴ the energy falls as 1 / √n. The field change grows as n¹⁄⁴.'):t('При c = 0,5 энергия стремится к постоянной. Изменение поля растёт как √n.','With c = 0.5 the energy approaches a constant. The field change grows as √n.'));
    growth(i);profile(j,q);
  }
  for(const key in mode)document.querySelectorAll('[data-'+key+']').forEach(b=>b.addEventListener('click',()=>{mode[key]=Number(b.dataset[key]);render();}));
  get('power').addEventListener('input',render);
  function threshold(){
    const a=val('alpha'),p=.25-a/2;
    put('alphaOut',fmt(a,2));
    put('threshold',a<.5?
      t('Супремум растёт. Степень логарифма равна ¼ − α/2 = ','The supremum grows. The power of ln b is ¼ − α/2 = ')+fmt(p,3)+'.':
      t('При α ≥ ½ супремум остаётся ограниченным. Стремление к нулю из оценки не следует.','For α ≥ ½ the supremum stays bounded. The bound does not imply decay to zero.'));
  }
  get('alpha').addEventListener('input',threshold);
  threshold();
  render();
})();
