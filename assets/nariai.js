(() => {
  'use strict';
  const samples = window.nariai59;
  const ru = document.documentElement.lang === 'ru';
  const t = (r,e) => ru?r:e;
  const get = k => document.getElementById(k+'59');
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



  const mode={radius:2,view:0,mass:0};
  function series(data,i){
    const v=mode.view, observed=data.map(q=>q[[5,7,12][v]]);
    const limit=data.map(q=>v===0?q[8]*Math.sqrt(q[6]):q[v===1?8:13]);
    const all=observed.concat(limit);
    const x=j=>77+450*j/13;
    let y,ticks;
    if(v===0){
      y=t=>207-177*Math.log(t)/Math.log(512);
      ticks=[1,4,16,64,256];
    }else{
      const lo=Math.min(...all),hi=Math.max(...all);
      const a=lo-.06*(hi-lo),b=hi+.08*(hi-lo);
      y=t=>207-177*(t-a)/(b-a);
      ticks=Array.from({length:5},(_,j)=>a+(b-a)*j/4);
    }
    let s=start;
    for(const k of ticks)s+=line(77,y(k),527,y(k))+label(67,y(k)+5,v===0?k:fmt(k,3),'end');
    for(const j of [0,3,6,9,13])s+=label(x(j),234,data[j][0]);
    s+=trace(limit.map((q,j)=>[x(j),y(q)]),purple,2.3);
    s+=trace(observed.map((q,j)=>[x(j),y(q)]),green,2.6);
    s+=line(x(i),y(observed[i]),x(i),207,'#91919a');
    observed.forEach((q,j)=>{s+=dot(x(j),y(q),j===i?'white':green,j===i?6.8:3.8);});
    get('series').innerHTML=s+'</g>';
    put('axis',['ℒ','ℒ / √ln b',t('Левая часть (6)','Left side of (6)')][v]);
    put('explain',[
      t('По горизонтали — L. Обе шкалы логарифмические. Фиолетовая кривая показывает главный член формулы (5).','L is on the horizontal axis. Both scales are logarithmic. The purple curve gives the leading term of equation (5).'),
      t('По горизонтали — L в логарифмическом масштабе. Отношение приближается к пределу для этого семейства.','The horizontal axis shows L on a log scale. The ratio approaches the limit for this family.'),
      t('По горизонтали — L в логарифмическом масштабе. Приёмная траектория даёт ','The horizontal axis shows L on a log scale. The selected path gives ')+fmt(observed[i],6)+t(' при пределе ',' with limit ')+fmt(limit[i],6)+'.'
    ][v]);
  }
  function slice(){
    const oval=(x,r,c)=>'<ellipse cx="'+x+'" cy="91" rx="'+.26*r+'" ry="'+r+'" fill="none" stroke="'+c+'" stroke-width="1.5"/>';
    let s=start+line(17,91,541,91);
    for(const direction of [-1,1]){
      const y=91+direction*45;
      s+='<path d="M23 91 Q48 '+y+' 129 '+y+'" fill="none" stroke="#aaa" stroke-width="2"/>';
      s+=line(129,y,402,y+direction*2,green,2.2);
      s+='<path d="M402 '+(y+direction*2)+' Q444 '+(y+direction*7)+' 538 '+(y+direction*7)+'" fill="none" stroke="'+purple+'" stroke-width="2" stroke-dasharray="6 5"/>';
    }
    s+=dot(23,91,'white',3.5)+oval(76,37,'#aaa')+oval(129,45,green)+oval(402,47,green)+oval(480,52,purple);
    for(let i=0;i<8;i++)s+=oval(158+30*i,45.2+i*.22,'#346354');
    s+=label(68,170,t('Центр','Centre'))+label(262,170,t('Длинный участок','Long section'))+label(478,170,t('Конец','Outer end'));
    s+=line(142,22,389,22,green)+label(264,16,'2η₁');
    get('slice').innerHTML=s+'</g>';
  }
  function render(){
    Object.entries(mode).forEach(([key,num])=>pressed(key,num));
    const i=val('step')-3;
    const selected=samples.filter(v=>v[1]===[.75,2/3,.5][mode.radius]);
    const q=selected[i];
    put('stepOut',q[0]);put('fieldC',fmt(q[5],5));put('tide',fmt(q[6],4));
    put('coef',fmt(q[7],6));put('predA',fmt(q[8],6));
    put('width',fmt(q[11]+q[0],4));put('priceC',fmt(q[11],4));
    series(selected,i);
    put('massInfo',mode.mass?
      t('Если снять ограничение на массу на бесконечности, существует пример с ограниченной начальной энергией и ограниченной второй фундаментальной формой. Вариация поля растёт как √ln b по порядку. Начальная скорость убывания радиуса одинакова во всех решениях.','With no cap on mass at infinity, an example has bounded initial proper energy and bounded extrinsic curvature. Field variation is of order √ln b even at a fixed initial rate of radial contraction.'):
      t('При фиксированной массе для достижения прежнего ведущего коэффициента начальная энергия должна расти хотя бы пропорционально √ln b. Такой порядок достаточен. При фиксированных массе и начальной энергии точный порядок роста вариации установлен в дополнении 13.','At fixed mass, reaching the previous leading coefficient requires initial energy to grow at least in proportion to √ln b. That order suffices. Supplement 13 establishes the growth order at fixed mass and initial energy.'));
    get('draft').href='../../notes/'+(mode.mass?'boosted-shell':'fixed-mass')+'-draft.ru.html';
  }
  for(const name in mode)document.querySelectorAll('[data-'+name+']').forEach(b=>b.addEventListener('click',()=>{mode[name]=Number(b.dataset[name]);render();}));
  get('step').addEventListener('input',render);
  slice();render();
})();
